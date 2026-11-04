#!/usr/bin/env python3
"""Generate the 3D cylindrical BCR cases (replaces the quasi-2D matrix in the paper).

Main matrix (full factorial, 18 cases), names c3D_D{100,300,500}_jg{0p575,11p5}_{lam,BIT,BITCB}:
    column diameter D : 0.10, 0.30, 0.50 m; melt 1.15 m, domain ending at the melt surface (degassing top)
                        -- the free surface met the O-grid block corners: spurious gas velocities, dt ~1e-4 s
                        and FPE crashes (user decision 2026-10-23); pressure initialised hydrostatically
    mesh              : 5-block O-grid, nominal cell size 10 mm (axial 10 mm)
    gas injection     : orifices on a hexagonal lattice of pitch 0.10 m (>= 30 mm from the wall:
                        1 / 7 / 19 orifices), each a separate patch of radius 11.3 mm (~2x2 faces) with
                        the same volumetric gas flow Q_o = j_g * pi R^2 / N_o (flowRateInletVelocity
                        at a fixed inlet gas fraction)
    gas flux j_g      : 0.575 mm/s (lab) and 11.5 mm/s, over the full cross-section, inlet conditions
    physics level     : lam / BIT / BITCB as in generate.py (Tomiyama lift + wall lubrication with
                        Cwd = D in all; Burns dispersion with turbulence; Liao C/B with CPackMax 2)
    bubble size groups: 5 per doubling of diameter (volume ratio 1.52), 2.0-49 mm (24 groups)

Extra cases (--set): mesh (D100 high BITCB at 5 mm), sizegrid (D100 high BITCB with 3 and 9
groups per doubling), controls (D300: high noBIT/noIF/noWE, lab noIF), validation (Upham column,
D = 0.03 m, single orifice, 2.5 mm cells, 1040 and 1065 C).

Usage: python3 generate3D.py [--set main|mesh|sizegrid|controls|validation|all] [--only SUBSTR]
"""
import argparse
import math
import re
import shutil
from pathlib import Path

import generate as g   # quasi-2D generator: physics dictionaries, headers, job script

HERE = Path(__file__).resolve().parent
OUT = HERE / "cases3D"
TEMPLATE = g.TEMPLATE

HMELT = 1.15
# headspace above the melt: the melt swells by ~alpha_g H (~7 cm at the higher gas velocity)
GAP = {"jg0p575": 0.05, "jg11p5": 0.15}
P_BASE = 1e5 + 9500 * 9.81 * HMELT        # base pressure of the unaerated melt (p_top + rho_l g H), Pa
M_FEED = 1 / (0.6164 / 16.043e-3 + 0.3836 / 39.948e-3)   # feed molar mass (80/20 CH4/Ar), kg/mol
H = 1.40
PITCH = 0.10
WALL_MARGIN = 0.03
R_ORIFICE = 0.0113
TAVG = 40.0   # statistics over [TAVG, END]: the low-flux wide columns develop over ~30 s
END = 80.0
DIAMETERS = {"D100": 0.10, "D300": 0.30, "D500": 0.50}
# j_g name: (j_g [m/s], inlet gas fraction at the orifices, initial melt holdup)
FLUXES = {"jg0p575": (5.75e-4, 0.05, 0.003), "jg11p5": (1.15e-2, 0.30, 0.03)}
NPROC = {"D100": (1, 4, 1), "D300": (2, 4, 2), "D500": (2, 8, 2), "D030": (1, 8, 1)}
MESH = "ogrid"    # 5-block O-grid without boundary layers (user choice 2026-10-23); "snappy" crashed at the free surface


def gas_groups(n_per_doubling, dmax=0.049):
    kmax = int(round(n_per_doubling * math.log2(dmax / g.D_INLET)))
    ks = range(-2 * n_per_doubling, kmax + 1)
    return [g.D_INLET * 2.0 ** (k / n_per_doubling) for k in ks], 2 * n_per_doubling


def orifices(D):
    R = D / 2
    pts = []
    n = int(R / PITCH) + 2
    for i in range(-n, n + 1):
        for j in range(-n, n + 1):
            x = PITCH * (i + 0.5 * j)
            z = PITCH * (math.sqrt(3) / 2 * j)
            if math.hypot(x, z) <= R - WALL_MARGIN + 1e-9:
                pts.append((round(x, 6), round(z, 6)))
    pts = pts or [(0.0, 0.0)]   # narrow columns (e.g. the D = 0.03 m validation): one central orifice
    return sorted(pts, key=lambda p: (math.hypot(*p), math.atan2(p[1], p[0])))


def f(x):
    return g.fmt(x)


def set_patch_block(t, patch, body):
    """Replace the entries of one boundary patch of a field file."""
    t, n = re.subn(r"(\n\s*" + patch + r"\s*\{)[^}]*\}", lambda m: m.group(1) + "\n" + body + "\n    }", t, count=1)
    assert n == 1, patch
    return t


def hydrostatic_zones(R, dy, alpha0, h=H):
    """setFields zones that initialise p hydrostatically, one box per axial cell layer of the melt.

    multiphaseEuler takes the gas density from p and resets p_rgh = p - rho gh at every pressure
    corrector, so the template's uniform p (2e5) leaves the gas in the upper melt and the freeboard
    over-compressed: the melt column then rings on its bubble cushion (+-40 kPa, ~100 m/s gas in the
    freeboard) and p goes negative in the 0.03 m column (sqrt(Re) FPE in RanzMarshall).
    Returns (zone text, p_top, uniform melt p_rgh)."""
    tp = (TEMPLATE / "constant/physicalProperties.metal").read_text()
    rho_l = float(re.search(r"equationOfState\s*\{\s*rho\s+([0-9.eE+-]+);", tp).group(1))
    tp = (TEMPLATE / "0/p_rgh").read_text()
    p_top = float(re.search(r"outlet\s*\{[^}]*?\bp\s+uniform\s+([0-9.eE+-]+);", tp).group(1))
    rho = (1 - alpha0) * rho_l   # gas weight neglected (< 1e-4 of the melt)
    ny = int(round(h / dy))
    dya = h / ny
    zones = []
    k = 0
    while (k + 0.5) * dya < HMELT:
        y = (k + 0.5) * dya
        zones.append(f"""    p{k}
    {{
        type    box;
        box     ({f(-R - 0.01)} {k * dya:.8f} {f(-R - 0.01)}) ({f(R + 0.01)} {(k + 1) * dya:.8f} {f(R + 0.01)});
        values  {{ p {p_top + rho * 9.81 * (HMELT - y):.1f}; }}
    }}""")
        k += 1
    return "\n".join(zones), p_top, p_top + rho * 9.81 * HMELT


# ------------------------------------------------------------------- mesh
def block_mesh(D, dx, dy, h=H):
    """5-block O-grid, axis along y; x-z cross-section; domain height h."""
    R = D / 2
    a = 0.55 * R
    c = R / math.sqrt(2)
    nt = max(2, int(round(2 * a / dx)))
    nr = max(1, int(round((R - a) / dx)))
    ny = int(round(h / dy))
    inner = [(-a, -a), (a, -a), (a, a), (-a, a)]
    outer = [(-c, -c), (c, -c), (c, c), (-c, c)]
    verts = []
    for y in (0.0, h):
        for (x, z) in inner + outer:
            verts.append(f"    ({f(x)} {f(y)} {f(z)})")

    def i(k, L):
        return 8 * L + k

    def o(k, L):
        return 8 * L + 4 + k

    def hexb(b, n1, n2):
        top = [v + 8 for v in b]
        return f"    hex ({' '.join(map(str, b + top))}) ({n1} {n2} {ny}) simpleGrading (1 1 1)"

    # bottom-level vertex quadruples (x1 tangential, x2 radial inward, x3 = +y)
    centre = [i(0, 0), i(3, 0), i(2, 0), i(1, 0)]
    sides = [
        [o(0, 0), o(3, 0), i(3, 0), i(0, 0)],   # -x
        [o(3, 0), o(2, 0), i(2, 0), i(3, 0)],   # +z
        [o(2, 0), o(1, 0), i(1, 0), i(2, 0)],   # +x
        [o(1, 0), o(0, 0), i(0, 0), i(1, 0)],   # -z
    ]
    blocks = [hexb(centre, nt, nt)] + [hexb(s, nt, nr) for s in sides]
    arcs = []
    for L, y in ((0, 0.0), (1, h)):
        arcs += [f"    arc {o(0, L)} {o(3, L)} ({f(-R)} {f(y)} 0)",
                 f"    arc {o(3, L)} {o(2, L)} (0 {f(y)} {f(R)})",
                 f"    arc {o(2, L)} {o(1, L)} ({f(R)} {f(y)} 0)",
                 f"    arc {o(1, L)} {o(0, L)} (0 {f(y)} {f(-R)})"]
    quads = [centre] + sides
    bottom = [f"({q[0]} {q[3]} {q[2]} {q[1]})" for q in quads]
    top = [f"({q[0] + 8} {q[1] + 8} {q[2] + 8} {q[3] + 8})" for q in quads]
    wall = [f"({s[0]} {s[1]} {s[1] + 8} {s[0] + 8})" for s in sides]

    def patch(name, typ, faces):
        body = "\n".join(f"            {x}" for x in faces)
        return f"    {name}\n    {{\n        type {typ};\n        faces\n        (\n{body}\n        );\n    }}"

    cells = (nt * nt + 4 * nt * nr) * ny
    txt = g.HEADER.format(cls="dictionary", loc="system", obj="blockMeshDict") + f"""
convertToMeters 1;

// D = {D} m, O-grid inner half-side 0.55 R, {nt} tangential x {nr} radial, {ny} axial: {cells} cells
vertices
(
{chr(10).join(verts)}
);

blocks
(
{chr(10).join(blocks)}
);

edges
(
{chr(10).join(arcs)}
);

boundary
(
{patch('bottomWall', 'wall', bottom)}
{patch('outlet', 'patch', top)}
{patch('wall', 'wall', wall)}
);
"""
    return txt, cells


def snappy_mesh(D, dx, dy):
    """Cartesian background box (column axis on a mesh vertex) + snappyHexMesh to a cylinder.

    The O-grid's singular block-corner vertices produce spurious gas fluxes at the free surface
    (high density ratio) that limit the time step to ~1e-4 s; a Cartesian core avoids them.
    """
    R = D / 2
    m = int(math.ceil(R / dx)) + 1
    half = m * dx
    ny = int(round(H / dy))
    hdr = g.HEADER.format(cls="dictionary", loc="system", obj="blockMeshDict")
    bm = hdr + f"""
convertToMeters 1;

// background box for snappyHexMesh: {2 * m} x {2 * m} x {ny} cells of {dx} m (axis on a vertex)
vertices
(
    ({f(-half)} 0 {f(-half)}) ({f(half)} 0 {f(-half)}) ({f(half)} 0 {f(half)}) ({f(-half)} 0 {f(half)})
    ({f(-half)} {f(H)} {f(-half)}) ({f(half)} {f(H)} {f(-half)}) ({f(half)} {f(H)} {f(half)}) ({f(-half)} {f(H)} {f(half)})
);

blocks
(
    hex (0 3 2 1 4 7 6 5) ({2 * m} {2 * m} {ny}) simpleGrading (1 1 1)
);

boundary
(
    bottomWall {{ type wall; faces ((0 1 2 3)); }}
    outlet {{ type patch; faces ((4 7 6 5)); }}
    box {{ type patch; faces ((0 4 5 1) (1 5 6 2) (2 6 7 3) (3 7 4 0)); }}
);
"""
    ip = (0.37 * dx, 0.5 * H + 0.37 * dy, 0.29 * dx)
    sh = g.HEADER.format(cls="dictionary", loc="system", obj="snappyHexMeshDict") + f"""
castellatedMesh true;
snap            true;
addLayers       false;

geometry
{{
    wall
    {{
        type    searchableCylinder;
        point1  (0 -0.1 0);
        point2  (0 {f(H + 0.1)} 0);
        radius  {f(R)};
    }}
}}

castellatedMeshControls
{{
    maxLocalCells       5000000;
    maxGlobalCells      10000000;
    minRefinementCells  0;
    nCellsBetweenLevels 1;
    features            ();
    refinementSurfaces
    {{
        wall {{ level (0 0); patchInfo {{ type wall; }} }}
    }}
    resolveFeatureAngle 30;
    refinementRegions   {{}}
    insidePoint         ({f(ip[0])} {f(ip[1])} {f(ip[2])});
    allowFreeStandingZoneFaces true;
}}

snapControls
{{
    nSmoothPatch    3;
    tolerance       2.0;
    nSolveIter      100;
    nRelaxIter      5;
    nFeatureSnapIter 10;
}}

addLayersControls
{{
    relativeSizes   true;
    layers          {{}}
    expansionRatio  1.0;
    finalLayerThickness 0.3;
    minThickness    0.1;
}}

meshQualityControls
{{
    #includeEtc "caseDicts/mesh/generation/meshQualityDict"
}}

mergeTolerance 1e-6;
"""
    cells = int(round(math.pi * R ** 2 / dx ** 2)) * ny
    return bm, sh, cells


def topo_set(D, r_orifice):
    acts = []
    for k, (x, z) in enumerate(orifices(D)):
        acts.append(f"""    {{
        name    orifice{k};
        type    faceSet;
        action  new;
        source  cylinderToFace;
        point1  ({f(x)} -0.001 {f(z)});
        point2  ({f(x)} 0.001 {f(z)});
        radius  {f(r_orifice)};
    }}
    {{
        name    orifice{k};
        type    faceSet;
        action  subset;
        source  patchToFace;
        patch   bottomWall;
    }}""")
    return g.HEADER.format(cls="dictionary", loc="system", obj="topoSetDict") + \
        "\nactions\n(\n" + "\n".join(acts) + "\n);\n"


def create_patch(D):
    ps = []
    for k, _ in enumerate(orifices(D)):
        ps.append(f"""    inlet{k}
    {{
        patchInfo
        {{
            type        patch;
            inGroups    (inlet);
        }}
        constructFrom set;
        set         orifice{k};
    }}""")
    return g.HEADER.format(cls="dictionary", loc="system", obj="createPatchDict") + \
        "\npointSync false;\n\npatches\n{\n" + "\n".join(ps) + "\n}\n"


# ------------------------------------------------------------------- 0/
def remove_entry(text, name):
    return re.sub(r"\n\s*" + name + r"\s*\{[^{}]*\}", "", text, count=1)


def to_3d_bcs(text):
    text = remove_entry(text, "rightWall")
    text = remove_entry(text, "frontAndBack")
    text = remove_entry(text, "bottomWall")
    m = re.search(r"\n(\s*)leftWall\s*\{[^{}]*\}", text)
    if m:
        blk = m.group(0)
        text = text.replace(blk, blk.replace("leftWall", "wall") + blk.replace("leftWall", "bottomWall"), 1)
    return text


def set_inlet_block(text, body):
    new, n = re.subn(r"(\n\s*inlet\s*\{)[^{}]*(\})", lambda m: m.group(1) + body + m.group(2), text, count=1)
    assert n == 1
    return new


F_GAS_3D = g.F_GAS_BODY.replace('"(leftWall|rightWall|bottomWall)"', '"(wall|bottomWall)"').replace(
    """    frontAndBack
    {{
        type            empty;
    }}
""", "")


# ------------------------------------------------------------------- system/functions
def functions(level, D, layer_patches):
    R = D / 2
    rans = level != "lam"
    # bulk melt averages below the evaluation plane: the resolved free surface (and the swollen melt) lies above
    melt = f"({f(-R - 0.01)} -0.001 {f(-R - 0.01)}) ({f(R + 0.01)} 1.10 {f(R + 0.01)})"
    turb = " k.metal" if rans else ""
    probes = [(0, 0.3), (0, 0.6), (0, 0.9), (R / 2, 0.6), (R - 0.008, 0.6)]
    probe_list = "\n".join(f"        ({f(x)} {f(y)} 0)" for x, y in probes)
    avg = ["alpha.gas", "alpha.solid", "aInt", "NCH4", "NAr", "d.gas", "U.gas"]
    avg_lines = "\n".join(f"            {x} {{ mean on; prime2Mean off; base time; }}" for x in avg)
    avg_lines += "\n            U.metal { mean on; prime2Mean on; base time; }"
    if rans:
        avg_lines += "\n            k.metal { mean on; prime2Mean off; base time; }"
    # phase-weighted velocities <alpha_k U_k>/<alpha_k> are formed in post-processing from these means
    avg_lines += "".join(f"\n            {x} {{ mean on; prime2Mean off; base time; }}"
                         for x in ("alpha.metal", "alphaU.gas", "alphaU.metal"))
    mean_fields = ("alphaMean.gas alphaMean.solid aIntMean NCH4Mean NArMean dMean.gas UMean.gas "
                   "UMean.metal UPrime2Mean.metal" + (" kMean.metal" if rans else "")
                   + " alphaMean.metal alphaUMean.gas alphaUMean.metal")
    lines = ""
    for y in (0.25, 0.50, 0.75, 1.00):
        tag = f"y{int(round(y * 100)):03d}"
        lines += f"""
        {tag}
        {{
            type    lineUniform;
            axis    x;
            start   ({f(-R + 0.002)} {f(y)} 0);
            end     ({f(R - 0.002)} {f(y)} 0);
            nPoints 101;
        }}"""
    return g.HEADER.format(cls="dictionary", loc="system", obj="functions") + f"""
// Instantaneous molar fluxes of CH4 and Ar of the gas phase [mol m-2 s-1, vertical component] and
// interfacial area density 6 alpha/d [1/m]; their time averages give flux-based conversion and
// d32 = 6 <alpha>/<aInt> profiles (no products of averaged fields)
gasFluxes
{{
    type            coded;
    libs            ("libutilityFunctionObjects.so");
    name            gasFluxes;
    codeExecute
    #{{
        const scalar Rgas = 8.314462618;
        const scalar MCH4 = 16.043e-3, MH2 = 2.016e-3, MAr = 39.948e-3;
        const wordList names({{"NCH4", "NAr", "aInt"}});
        if (!mesh().foundObject<volScalarField>("NCH4"))
        {{
            forAll(names, i)
            {{
                volScalarField* fld = new volScalarField
                (
                    IOobject
                    (
                        names[i], mesh().time().name(), mesh(),
                        IOobject::NO_READ, IOobject::NO_WRITE
                    ),
                    mesh(),
                    dimensionedScalar(dimless, 0)
                );
                fld->store();
            }}
        }}
        const scalarField& a = mesh().lookupObject<volScalarField>("alpha.gas").primitiveField();
        const scalarField& p = mesh().lookupObject<volScalarField>("p").primitiveField();
        const scalarField& T = mesh().lookupObject<volScalarField>("T.gas").primitiveField();
        const scalarField& Yc = mesh().lookupObject<volScalarField>("CH4.gas").primitiveField();
        const scalarField& Yh = mesh().lookupObject<volScalarField>("H2.gas").primitiveField();
        const scalarField& Ya = mesh().lookupObject<volScalarField>("Ar.gas").primitiveField();
        const scalarField& d = mesh().lookupObject<volScalarField>("d.gas").primitiveField();
        const vectorField& U = mesh().lookupObject<volVectorField>("U.gas").primitiveField();
        scalarField& Nc = mesh().lookupObjectRef<volScalarField>("NCH4").primitiveFieldRef();
        scalarField& Na = mesh().lookupObjectRef<volScalarField>("NAr").primitiveFieldRef();
        scalarField& ai = mesh().lookupObjectRef<volScalarField>("aInt").primitiveFieldRef();
        forAll(a, i)
        {{
            const scalar sumN = max(Yc[i]/MCH4 + Yh[i]/MH2 + Ya[i]/MAr, small);
            const scalar C = p[i]/(Rgas*T[i]);
            Nc[i] = a[i]*C*(Yc[i]/MCH4)/sumN*U[i].y();
            Na[i] = a[i]*C*(Ya[i]/MAr)/sumN*U[i].y();
            ai[i] = 6*a[i]/max(d[i], small);
        }}
        // phase-weighted velocities: <alpha_k U_k>/<alpha_k> from the time averages of these products
        if (!mesh().foundObject<volVectorField>("alphaU.gas"))
        {{
            const wordList vnames({{"alphaU.gas", "alphaU.metal"}});
            forAll(vnames, i)
            {{
                volVectorField* fld = new volVectorField
                (
                    IOobject
                    (
                        vnames[i], mesh().time().name(), mesh(),
                        IOobject::NO_READ, IOobject::NO_WRITE
                    ),
                    mesh(),
                    dimensionedVector(dimVelocity, Zero)
                );
                fld->store();
            }}
        }}
        const scalarField& al = mesh().lookupObject<volScalarField>("alpha.metal").primitiveField();
        const vectorField& Ul = mesh().lookupObject<volVectorField>("U.metal").primitiveField();
        mesh().lookupObjectRef<volVectorField>("alphaU.gas").primitiveFieldRef() = a*U;
        mesh().lookupObjectRef<volVectorField>("alphaU.metal").primitiveFieldRef() = al*Ul;
    #}};
}}

// Outlet: area-integrated instantaneous fluxes through the plane y = 1.10 m (time series)
plane110
{{
    type            surfaceFieldValue;
    libs            ("libfieldFunctionObjects.so");
    writeControl    runTime;
    writeInterval   0.1;
    writeFields     false;
    select          sampledSurface;
    sampledSurface
    {{
        type        cuttingPlane;
        planeType   pointAndNormal;
        pointAndNormalDict
        {{
            point   (0 1.10 0);
            normal  (0 1 0);
        }}
        interpolate false;
    }}
    operation       areaIntegrate;
    fields          (NCH4 NAr alpha.gas aInt);
}}

probes
{{
    type            probes;
    libs            ("libsampling.so");
    writeControl    runTime;
    writeInterval   0.05;
    fields          (alpha.gas U.gas U.metal d.gas{turb});
    probeLocations
    (
{probe_list}
    );
}}

meltAverage
{{
    type            volFieldValue;
    libs            ("libfieldFunctionObjects.so");
    writeControl    runTime;
    writeInterval   0.1;
    writeFields     false;
    select          cellZone;
    cellZone
    {{
        type    box;
        box     {melt};
    }}
    operation       volAverage;
    fields          (alpha.gas alpha.solid aInt{turb});
}}

// Maximum phase speeds in the melt below the measurement plane (checks that the velocity bounds
// of the freeboard never act in the melt)
meltMaxSpeed
{{
    type            volFieldValue;
    libs            ("libfieldFunctionObjects.so");
    writeControl    runTime;
    writeInterval   0.1;
    writeFields     false;
    select          cellZone;
    cellZone
    {{
        type    box;
        box     ({f(-R - 0.01)} -0.001 {f(-R - 0.01)}) ({f(R + 0.01)} 1.10 {f(R + 0.01)});
    }}
    operation       maxMag;
    fields          (U.gas U.metal U.solid);
}}

meltGasWeighted
{{
    $meltAverage;
    weightField     alpha.gas;
    fields          (d.gas CH4.gas H2.gas Ar.gas);
}}

bubbleSizeDistribution
{{
    type                populationBalanceSizeDistribution;
    libs                ("libmultiphaseEulerFunctionObjects.so");
    writeControl        runTime;
    writeInterval       1;
    populationBalance   bubbles;
    functionType        volumeConcentration;
    coordinateType      diameter;
    normalise           true;
    setFormat           raw;
    cellZone
    {{
        type    box;
        box     {melt};
    }}
}}

fieldAverage
{{
    type            fieldAverage;
    libs            ("libfieldFunctionObjects.so");
    startTime       {f(TAVG)};   // OF13 keyword (timeStart is ignored)
    writeControl    writeTime;
    fields
    (
{avg_lines}
    );
}}

// Cross-section-averaged axial profiles of the time-averaged fields (last write = full window)
layerProfiles
{{
    type            layerAverage;
    libs            ("libfieldFunctionObjects.so");
    startTime       {f(TAVG)};   // OF13 keyword (timeStart is ignored)
    writeControl    writeTime;
    setFormat       raw;
    patches         ({' '.join(layer_patches)});
    axis            y;
    fields          ({mean_fields});
}}

// Radial profiles (through the axis, along x) of the time-averaged fields
radialProfiles
{{
    type                sets;
    libs                ("libsampling.so");
    startTime           {f(TAVG)};   // OF13 keyword (timeStart is ignored)
    writeControl        writeTime;
    interpolationScheme cell;
    setFormat           raw;
    fields              ({mean_fields});
    sets
    ({lines}
    );
}}

alphaFloor
{{
    type            coded;
    libs            ("libutilityFunctionObjects.so");
    name            alphaFloor;
    codeExecute
    #{{
        const wordList alphaNames
        ({{
            "alpha.gas", "alpha.metal", "alpha.solid"
        }});
        forAll(alphaNames, i)
        {{
            volScalarField& a =
                mesh().lookupObjectRef<volScalarField>(alphaNames[i]);
            a.primitiveFieldRef() = max(a.primitiveField(), scalar(1e-9));
        }}
    #}};
}}
"""


ALLRUN3D = """#!/bin/sh
# {name}: D = {D} m, j_g = {jg} m/s, level {level}, {cells} cells, {norif} orifice(s)
# Run on a Rocks compute node through runCase.sh:  qsub runCase.sh
cd "${{0%/*}}" || exit 1
. "$WM_PROJECT_DIR/bin/tools/RunFunctions"

nProc=$(getNumberOfProcessors)

if [ ! -d processor0 ] && [ ! -f log.foamRun ]; then
    rm -rf 0                  # mesh first: createPatch would rewrite existing fields
    runApplication blockMesh
    [ -f system/snappyHexMeshDict ] && runApplication snappyHexMesh -overwrite
    runApplication topoSet
    runApplication createPatch -overwrite
    runApplication checkMesh
    cp -r 0.orig 0
    for f in alpha.gas alpha.metal alpha.solid T.gas T.metal T.solid; do
        cp 0/$f.orig 0/$f
    done
    runApplication setFields
    runApplication decomposePar
    mpirun -np $nProc foamRun -parallel > log.foamRun 2>&1
else
    foamDictionary -entry startFrom -set latestTime system/controlDict > /dev/null
    [ -d processor0 ] || runApplication -o decomposePar -latestTime
    mpirun -np $nProc foamRun -parallel >> log.foamRun 2>&1
fi

runApplication -o reconstructPar -newTimes
rm -rf processor*
"""


def make_case(name, D, fname, level, dx=0.01, dy=0.01, n_per_doubling=5, T=1313.15,
              variant=None, r_orifice=R_ORIFICE, nproc=None, end=END, hydrostatic=True, jg_scale=1.0, degassing=False,
              gap="auto"):
    jg, alpha_in, alpha0 = FLUXES[fname]
    if gap == "auto":     # campaign default (2026-10-24): gas headspace above the resolved free surface
        gap = None if degassing else GAP[fname]
    if gap is not None:   # gas headspace of height gap above the melt (Upham-like), free surface resolved
        degassing = False
    htop = HMELT if degassing else (HMELT + gap if gap is not None else H)
    jg *= jg_scale   # e.g. validation at 1065 C: same molar feed, volume flow scaled with T
    case = OUT / name
    if case.exists():
        shutil.rmtree(case)
    for d in ("constant", "system", "0.orig"):
        (case / d).mkdir(parents=True)
    groups, i_inlet = gas_groups(n_per_doubling)
    g.GAS_GROUPS, g.I_INLET = groups, i_inlet

    # constant/
    for p in (TEMPLATE / "constant").iterdir():
        if p.is_file():
            shutil.copy2(p, case / "constant" / p.name)
    pp = case / "constant/phaseProperties"
    t = g.phase_properties(pp.read_text(), "BITCB" if level.startswith("BITCB") else level)
    # metal dispersed in gas (headspace residual, splashing): 20 um couples it to the gas in the surface cells
    t, n = re.subn(r"(\nmetal\s*\{.*?constantCoeffs\s*\{\s*d\s+)[0-9.eE+-]+;", r"\g<1>2e-5;", t, count=1, flags=re.S)
    assert n == 1
    pp.write_text(t)
    mt = case / "constant/momentumTransfer"
    mt.write_text(g.momentum_transfer(mt.read_text(), "lam" if level == "lam" else "BIT", D))
    (case / "constant/momentumTransport.metal").write_text(
        g.momentum_transport_metal("lam" if level == "lam" else "BIT"))
    if variant == "noBIT":
        p = case / "constant/momentumTransport.metal"
        s = p.read_text().replace("model           kOmegaSSTBIT;",
                                  "model           kOmegaSST;   // control: standard SST, no BIT sources")
        p.write_text(re.sub(r"\n\s*kOmegaSSTBITCoeffs\s*\{[^{}]*\}\n", "\n", s))
    elif variant in ("noIF", "noWE"):
        key = "interfacialFriction" if variant == "noIF" else "wakeEntrainment"
        s, n = re.subn(r"(" + key + r"\s+)on;", r"\1off;   // mechanism switch", pp.read_text())
        assert n == 1
        pp.write_text(s)

    # system/
    for p in ("controlDict", "fvSchemes", "fvSolution", "fvConstraints", "setFieldsDict"):
        shutil.copy2(TEMPLATE / "system" / p, case / "system" / p)
    if MESH == "snappy":
        bm, sh, cells = snappy_mesh(D, dx, dy)
        (case / "system/snappyHexMeshDict").write_text(sh)
    else:
        bm, cells = block_mesh(D, dx, dy, htop)
    (case / "system/blockMeshDict").write_text(bm)
    (case / "system/topoSetDict").write_text(topo_set(D, r_orifice))
    (case / "system/createPatchDict").write_text(create_patch(D))
    norif = len(orifices(D))
    layer_patches = ["bottomWall"] + [f"inlet{k}" for k in range(norif)]
    (case / "system/functions").write_text(functions(level, D, layer_patches))
    key = "D030" if D < 0.05 else f"D{int(round(D * 1000))}"
    nx, ny, nz = nproc or NPROC[key]
    (case / "system/decomposeParDict").write_text(
        g.HEADER.format(cls="dictionary", loc="system", obj="decomposeParDict") +
        f"\nnumberOfSubdomains {nx * ny * nz};\n\nmethod          simple;\n\nsimpleCoeffs\n{{\n"
        f"    n           ({nx} {ny} {nz});\n}}\n")
    fs = case / "system/fvSchemes"
    t = re.sub(r"nRequired\s+no;", "nRequired       yes;", fs.read_text())
    # the same (limited) non-orthogonal correction in the pressure Laplacian and in the face gradients: with a
    # corrected snGrad but an uncorrected Laplacian, buoyancy and pressure gradient do not balance at the
    # free surface on the skewed O-grid corner cells (spurious gas velocities, negative p)
    t, n1 = re.subn(r"(laplacianSchemes\s*\{\s*default\s+)[^;]*;", r"\1Gauss linear limited corrected 0.33;", t)
    t, n2 = re.subn(r"(snGradSchemes\s*\{\s*default\s+)[^;]*;", r"\1limited corrected 0.33;", t)
    assert n1 == 1 and n2 == 1
    fs.write_text(t)
    fv = case / "system/fvSolution"   # O-grid corner cells: non-orthogonal correction doubles the stable dt
    t, n = re.subn(r"nNonOrthogonalCorrectors\s+0;", "nNonOrthogonalCorrectors 2;", fv.read_text())
    assert n == 1
    # three outer correctors: with two, the pressure-velocity coupling in gas-continuous spray cells just above
    # the free surface of the wide columns at the higher gas velocity can diverge (gas velocity growing by a
    # constant factor per time step); a third outer iteration keeps it converged
    t, n = re.subn(r"nOuterCorrectors\s+2;", "nOuterCorrectors 3;", t)
    assert n == 1
    fv.write_text(t)
    cd = case / "system/controlDict"
    t = cd.read_text()
    for k, v in (("endTime", f(end)), ("writeInterval", "4"), ("writeFormat", "binary"),
                 ("maxDeltaT", "0.01")):
        t, n = re.subn(r"\n" + k + r"\s+[^;]*;", f"\n{k:<16}{v};", t, count=1)
        assert n == 1, k
    t, n = re.subn(r'(\nlibs\s+\([^)]*)\);', r'\1 "libsizeGroupsPositive.so" "libwallLubricationBounded.so");', t, count=1)
    assert n == 1, "libs"
    cd.write_text(t)
    R = D / 2
    fc = case / "system/fvConstraints"
    t, n = re.subn(r"\(-0\.01 1\.14 -0\.01\) \(0\.11 1\.45 0\.02\)",
                   f"({f(-R - 0.01)} 1.14 {f(-R - 0.01)}) ({f(R + 0.01)} {f(H + 0.05)} {f(R + 0.01)})",
                   fc.read_text())
    assert n == 2
    if T != 1313.15:
        t = t.replace("1313.15", f(T))
    # velocityGroup::scale() divides by the clipped sum of the size-group fractions: reset cells where all
    # fractions are <= 0 (BITCB crashed at 20-22 s) to the first listed group (gas: the injected size)
    ng = len(groups)
    gas_list = [f"f{i_inlet}.gas"] + [f"f{k}.gas" for k in range(ng) if k != i_inlet]
    t += (f"\ngasSizeGroupsPositive\n{{\n    type            sizeGroupsPositive;\n    field           f{ng - 1}.gas;\n"
          f"    groups          ({' '.join(gas_list)});\n}}\n"
          f"\nsolidSizeGroupsPositive\n{{\n    type            sizeGroupsPositive;\n    field           f8.solid;\n"
          f"    groups          ({' '.join(f'f{k}.solid' for k in range(9))});\n}}\n")
    fc.write_text(t)
    sf = case / "system/setFieldsDict"
    t, n = re.subn(r"box\s+\(0 0 0\) \(0\.10 1\.15 0\.01\);",
                   f"box     ({f(-R - 0.01)} -0.001 {f(-R - 0.01)}) ({f(R + 0.01)} {f(HMELT)} {f(R + 0.01)});",
                   sf.read_text())
    assert n == 1
    t = re.sub(r"(meltRegion.*?alpha\.gas\s+)[^;]*;", lambda m: m.group(1) + f(alpha0) + ";", t, count=1,
               flags=re.S)
    t = re.sub(r"(meltRegion.*?alpha\.metal\s+)[^;]*;", lambda m: m.group(1) + f(1 - alpha0 - 1e-8) + ";",
               t, count=1, flags=re.S)
    if T != 1313.15:
        t = t.replace("1313.15", f(T))
    if hydrostatic:   # all cases since 2026-10-23 (uniform p made the melt column ring)
        zones, p_top, prgh_melt = hydrostatic_zones(R, dy, alpha0, htop)
        t, n = re.subn(r"(defaultValues\s*\{)", rf"\1\n    p             {p_top:.1f};\n    p_rgh         {p_top:.1f};",
                       t)
        assert n == 1
        t, n = re.subn(r"(meltRegion.*?values\s*\{)", rf"\1\n            p_rgh       {prgh_melt:.1f};", t,
                       count=1, flags=re.S)
        assert n == 1
        t, n = re.subn(r"\n\}\s*(// \*+ //\s*)?$", "\n" + zones.replace("\\", "\\\\") + "\n}\n", t, count=1)
        assert n == 1
    sf.write_text(t)

    # 0.orig/
    Q = jg * math.pi * R ** 2 / norif
    for p in sorted((TEMPLATE / "0").iterdir()):
        n = p.name
        if not p.is_file() or re.match(r"f(\d+|Default)\.gas$", n):
            continue
        if n in ("alpha.gas", "alpha.metal", "alpha.solid", "T.gas", "T.metal", "T.solid"):
            continue
        t = to_3d_bcs(p.read_text())
        if n in ("U.gas", "U.solid"):   # no-slip side and bottom walls for all phases (user decision 2026-10-24)
            for wp in ("wall", "bottomWall"):
                t = set_patch_block(t, wp, "        type            noSlip;")
        if n == "alpha.gas.orig":
            t = g.set_patch_value(t, "inlet", f"uniform {f(alpha_in)}")
        elif n == "alpha.metal.orig":
            t = g.set_patch_value(t, "inlet", f"uniform {f(1 - alpha_in - 1e-8)}")
        elif n == "U.gas":
            # molar feed fixed: j_g is defined at the base pressure of the unaerated melt (as in the 1D model);
            # a volumetric inlet would lose feed as the swelling melt lowers the base pressure
            rho_in = P_BASE * M_FEED / (8.314462618 * T)
            t = set_inlet_block(t, f"""
        type                flowRateInletVelocity;
        massFlowRate        {rho_in * Q:.6e};   // per orifice: rho_in j_g pi R^2 / {norif}, rho_in = {rho_in:.5g} kg/m3
        rho                 rho.gas;
        rhoInlet            {rho_in:.6g};
        alpha               alpha.gas;
        value               uniform (0 0 0);
    """)
        if T != 1313.15 and n.startswith("T."):
            t = t.replace("1313.15", f(T))
        if degassing:   # domain ends at the melt surface: gas leaves, metal slips, solid may leave
            if n == "U.metal":
                t = set_patch_block(t, "outlet", "        type            slip;   // degassing top (melt surface)")
            elif n == "alpha.gas.orig":   # U.gas keeps pressureInletOutletVelocity: buoyant gas always leaves;
                # a fixed-value inletOutlet U traps gas under the lid (pocket -> alpha_g = 1 -> NaN at t = 0.46 s)
                t = set_patch_block(t, "outlet", "        type            inletOutlet;   // degassing top: no gas "
                                    "volume enters\n        inletValue      uniform 0;\n        value           uniform 0;")
            elif n == "alpha.metal.orig":
                # the slip U.metal does not close the lid: at the fixed-pressure outlet the phase flux follows the
                # pressure, so the melt swells out and flows back. Inflow must be pure metal; with zeroGradient the
                # inflow copied the gas-rich top cell, the lid sucked (p < p_top) and a gas cushion formed (high-flux crash)
                t = set_patch_block(t, "outlet", "        type            inletOutlet;   // melt re-enters as pure metal\n"
                                    "        inletValue      uniform 1;\n        value           uniform 1;")
        (case / "0.orig" / n).write_text(t)
    for k in range(len(groups)):
        (case / "0.orig" / f"f{k}.gas").write_text(
            g.HEADER.format(cls="volScalarField", loc="0", obj=f"f{k}.gas") +
            F_GAS_3D.format(val=1 if k == i_inlet else 0))
    (case / "0.orig/fDefault.gas").write_text(
        g.HEADER.format(cls="volScalarField", loc="0", obj="fDefault.gas") + F_GAS_3D.format(val=0))

    (case / "Allrun").write_text(ALLRUN3D.format(name=name, D=D, jg=jg, level=level, cells=cells,
                                                 norif=norif))
    (case / "Allrun").chmod(0o755)
    job = name.replace("c3D_", "").replace("_jg0p575", "d").replace("_jg11p5", "h").replace("_", "")
    (case / "runCase.sh").write_text(g.RUNCASE.format(job=job, np=nx * ny * nz))
    print(f"{name:34s} cells={cells:7d} orifices={norif:2d} groups={len(groups)} Q_o={Q:.3e} m3/s "
          f"np={nx * ny * nz}")
    return case


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--set", default="main", choices=["main", "mesh", "sizegrid", "controls", "validation", "all"])
    ap.add_argument("--only", default="")
    a = ap.parse_args()
    todo = []
    if a.set in ("main", "all"):
        for dn, D in DIAMETERS.items():
            for fn in FLUXES:
                for lev in ("lam", "BIT", "BITCB"):
                    todo.append((f"c3D_{dn}_{fn}_{lev}", dict(D=D, fname=fn, level=lev)))
    if a.set in ("mesh", "all"):
        # mesh independence at D = 0.10 m: all six configurations at 7.07 and 5 mm (ratio sqrt 2)
        for fn in FLUXES:
            for lev in ("lam", "BIT", "BITCB"):
                todo.append((f"c3D_D100_{fn}_{lev}_dx7p1", dict(D=0.10, fname=fn, level=lev,
                                                               dx=0.00707, dy=0.00707, nproc=(1, 8, 1))))
                todo.append((f"c3D_D100_{fn}_{lev}_dx5", dict(D=0.10, fname=fn, level=lev,
                                                             dx=0.005, dy=0.005, nproc=(2, 4, 2))))
        # check of the selected resolution at a larger diameter
        todo.append(("c3D_D300_jg11p5_BITCB_dx7p5", dict(D=0.30, fname="jg11p5", level="BITCB",
                                                         dx=0.0075, dy=0.0075, nproc=(2, 8, 2))))
    if a.set in ("sizegrid", "all"):
        for n in (3, 9):
            todo.append((f"c3D_D100_jg11p5_BITCB_sg{n}", dict(D=0.10, fname="jg11p5", level="BITCB",
                                                             n_per_doubling=n)))
    if a.set in ("controls", "all"):
        for fn, v in (("jg11p5", "noBIT"), ("jg11p5", "noIF"), ("jg11p5", "noWE"), ("jg0p575", "noIF")):
            todo.append((f"c3D_D300_{fn}_BITCB_{v}", dict(D=0.30, fname=fn, level="BITCB", variant=v)))
    if a.set in ("validation", "all"):
        for T, tag in ((1313.15, "T1040"), (1338.15, "T1065")):
            # 2.5 mm cells across the 3 cm tube. The free-surface blow-up at 3 s on this mesh was the unbounded
            # Tomiyama wall lubrication (1/y^2 at y = 1.25 mm); TomiyamaBounded (y >= d/2) removes it.
            todo.append((f"c3D_upham_{tag}_BITCB", dict(D=0.03, fname="jg0p575", level="BITCB", dx=0.0025,
                                                       dy=0.005, T=T, r_orifice=0.0025,
                                                       hydrostatic=True, jg_scale=T / 1313.15)))
        # mesh variation of the laboratory column (reviewer request, 2026-11-04): cells coarsened by sqrt 2
        # (3.54 mm across, 7.07 mm axially; 5 x 5 inner block). The orifice radius selects the centre face and its
        # four neighbours (face centres at 3.3 mm), about 54 mm2; with 2.5 mm it would select the centre face only.
        todo.append(("c3D_upham_T1040_BITCB_dx3p5", dict(D=0.03, fname="jg0p575", level="BITCB", dx=0.00354,
                                                         dy=0.00707, T=1313.15, r_orifice=0.0035, nproc=(1, 8, 1),
                                                         hydrostatic=True)))
    for name, kw in todo:
        if a.only in name:
            make_case(name, **kw)


if __name__ == "__main__":
    main()
