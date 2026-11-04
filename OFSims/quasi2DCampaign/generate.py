#!/usr/bin/env python3
"""Generate the quasi-2D BCR scale-up case matrix.

Full factorial (18 cases):
    column width W     : 0.10, 0.30, 0.50 m   (dx = 5 mm, single cell in depth)
    gas flux j_g       : 0.575 mm/s (lab, dilute) and 11.5 mm/s (~5 % holdup),
                         defined over the full column cross-section at inlet conditions
    physics level      : lam   - laminar metal, no coalescence/breakup
                         BIT   - k-omega SST + bubble-induced turbulence (kOmegaSSTBIT)
                                 + Burns turbulent dispersion
                         BITCB - BIT + Liao et al. (2015) coalescence and binary breakup

All levels: Tomiyama lift (Wellek aspect ratio) and Tomiyama wall lubrication on top of the
validated Ishii-Zuber drag / virtual mass set, bubble PB with 12 size groups 2.0-25.7 mm
(volume ratio 2, inlet group 8.09 mm), solid-carbon PB (9 groups, growth only), all freeboard
fixes of the W100mm_highHoldup case (see reference_quasi2d_freeboard_playbook memory).

Gas is injected through sparger strips of width WS at pitch PITCH (one strip per 0.10 m of
width, centred at 0.05 + 0.10 k), so every strip carries the same gas flow at every width.

Usage:  python3 generate.py [--only NAME_SUBSTRING] [--endTime 40]
Cases are written to ./cases/<name>; each has Allrun (case steps) and runCase.sh (SGE job on
Rocks: copies the case to the node's /tmp, runs Allrun, rsyncs back).
"""
import argparse
import re
import shutil
from pathlib import Path

HERE = Path(__file__).resolve().parent
TEMPLATE = HERE.parent / "quasi2DReactiveNiBi1040C_Catalan2022_IshiiZuber_surfaceReactionHWU_BIT_heating_W100mm_highHoldup"
OUT = HERE / "cases"

WIDTHS = {"W100": 0.10, "W300": 0.30, "W500": 0.50}
# name: (j_g [m/s], inlet phase velocity U_in [m/s], initial melt gas holdup)
FLUXES = {"jg0p575": (5.75e-4, 0.205, 0.003), "jg11p5": (1.15e-2, 0.23, 0.03)}
LEVELS = ("lam", "BIT", "BITCB")
NPROC = {"W100": (1, 4), "W300": (2, 4), "W500": (2, 6)}  # simple decomposition (nx, ny)

DX = 0.005
H = 1.30
NY = 260
HMELT = 1.15
DEPTH = 0.01
PITCH = 0.10
WS = 0.02
TAVG = 20.0

# bubble size groups: 8.09 mm x 2^(k/n), n groups per doubling of diameter, spanning
# 2.0-25.7 mm (n = 3: 12 groups, volume ratio 2; n = 9: 34 groups, volume ratio 1.26)
D_INLET = 8.09e-3
GAS_GROUPS = []
I_INLET = 0


def set_gas_groups(n_per_doubling):
    global GAS_GROUPS, I_INLET
    kmin, kmax = -2 * n_per_doubling, (5 * n_per_doubling) // 3
    GAS_GROUPS = [D_INLET * 2.0 ** (k / n_per_doubling) for k in range(kmin, kmax + 1)]
    I_INLET = -kmin


set_gas_groups(3)


def fmt(x):
    return f"{x:.6g}"


# ----------------------------------------------------------------------------- mesh
def block_mesh(W):
    """blockMeshDict with sparger strips (patch inlet) and bottom walls between them."""
    nStrips = int(round(W / PITCH))
    xs = [0.0]
    for k in range(nStrips):
        c = 0.05 + PITCH * k
        for x in (c - WS / 2, c + WS / 2):
            xs.append(round(x, 6))
    xs.append(W)
    # segments alternate wall, strip, wall, strip, ..., wall
    segs = list(zip(xs[:-1], xs[1:]))
    stripSeg = [i % 2 == 1 for i in range(len(segs))]

    def v(i, j, k):  # i: x breakpoint, j: 0 bottom / 1 top, k: 0 front / 1 back
        return 4 * i + 2 * j + k

    verts = []
    for x in xs:
        for y in (0.0, H):
            for z in (0.0, DEPTH):
                verts.append(f"    ({fmt(x)} {fmt(y)} {fmt(z)})")

    blocks, inlet, bottom, top, fb = [], [], [], [], []
    for i, (x0, x1) in enumerate(segs):
        nx = int(round((x1 - x0) / DX))
        hexv = [v(i, 0, 0), v(i + 1, 0, 0), v(i + 1, 1, 0), v(i, 1, 0),
                v(i, 0, 1), v(i + 1, 0, 1), v(i + 1, 1, 1), v(i, 1, 1)]
        blocks.append(f"    hex ({' '.join(map(str, hexv))}) ({nx} {NY} 1) simpleGrading (1 1 1)")
        bf = f"({v(i,0,0)} {v(i+1,0,0)} {v(i+1,0,1)} {v(i,0,1)})"
        (inlet if stripSeg[i] else bottom).append(bf)
        top.append(f"({v(i,1,0)} {v(i+1,1,0)} {v(i+1,1,1)} {v(i,1,1)})")
        fb.append(f"({v(i,0,0)} {v(i+1,0,0)} {v(i+1,1,0)} {v(i,1,0)})")
        fb.append(f"({v(i,0,1)} {v(i+1,0,1)} {v(i+1,1,1)} {v(i,1,1)})")
    n = len(xs) - 1
    left = f"({v(0,0,0)} {v(0,1,0)} {v(0,1,1)} {v(0,0,1)})"
    right = f"({v(n,0,0)} {v(n,1,0)} {v(n,1,1)} {v(n,0,1)})"

    def patch(name, typ, faces):
        body = "\n".join(f"            {f}" for f in faces)
        return f"    {name}\n    {{\n        type {typ};\n        faces\n        (\n{body}\n        );\n    }}"

    return HEADER.format(cls="dictionary", loc="system", obj="blockMeshDict") + f"""
convertToMeters 1;

// W = {W} m, {nStrips} sparger strip(s) of {WS} m at pitch {PITCH} m, dx = {DX} m
vertices
(
{chr(10).join(verts)}
);

blocks
(
{chr(10).join(blocks)}
);

boundary
(
{patch('inlet', 'patch', inlet)}
{patch('bottomWall', 'wall', bottom)}
{patch('outlet', 'patch', top)}
{patch('leftWall', 'wall', [left])}
{patch('rightWall', 'wall', [right])}
{patch('frontAndBack', 'empty', fb)}
);
"""


HEADER = """/*--------------------------------*- C++ -*----------------------------------*\\
  =========                 |
  \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\\\    /   O peration     | Website:  https://openfoam.org
    \\\\  /    A nd           | Version:  13
     \\\\/     M anipulation  |
\\*---------------------------------------------------------------------------*/
FoamFile
{{
    format      ascii;
    class       {cls};
    location    "{loc}";
    object      {obj};
}}
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
"""


# ----------------------------------------------------------------------------- 0/
def add_bottom_wall(text):
    """Duplicate the leftWall boundary entry as bottomWall (same wall treatment)."""
    m = re.search(r"\n(\s*)leftWall\s*\{[^{}]*\}", text)
    if not m or "bottomWall" in text:
        return text
    block = m.group(0)
    return text.replace(block, block + block.replace("leftWall", "bottomWall"), 1)


def set_patch_value(text, patch, value):
    """Replace 'value ...;' inside the named patch entry."""
    pat = re.compile(r"(\n\s*" + patch + r"\s*\{[^{}]*?value\s+)([^;]*)(;)", re.S)
    new, n = pat.subn(lambda m: m.group(1) + value + m.group(3), text, count=1)
    assert n == 1, f"no value entry in patch {patch}"
    return new


def set_internal(text, value):
    return re.sub(r"internalField\s+[^;]*;", f"internalField   {value};", text, count=1)


F_GAS_BODY = """
dimensions      [];

internalField   uniform {val};

boundaryField
{{
    inlet
    {{
        type            fixedValue;
        value           uniform {val};
    }}
    outlet
    {{
        type            zeroGradient;
    }}
    "(leftWall|rightWall|bottomWall)"
    {{
        type            zeroGradient;
    }}
    frontAndBack
    {{
        type            empty;
    }}
}}

sources
{{
    surfaceReactionDrivenPhaseChange
    {{
        type            interfacialGrowthSizeGroup;
    }}
}}
"""


def f_gas(name, val):
    return HEADER.format(cls="volScalarField", loc="0", obj=name) + F_GAS_BODY.format(val=val)


# ----------------------------------------------------------------------------- constant/
def phase_properties(text, level):
    groups = "\n".join(f"           f{k} {{ dSph {D:.4e}; }}" for k, D in enumerate(GAS_GROUPS))
    # gas sizeGroups = first sizeGroups list in the file
    text, n = re.subn(r"(gas\s*\{.*?sizeGroups\s*\(\n).*?(\n\s*\);)",
                      lambda m: m.group(1) + groups + m.group(2), text, count=1, flags=re.S)
    assert n == 1
    if level == "BITCB":
        models = """
        coalescenceModels
        (
            Liao
            {
                turbulence      on;
                buoyancy        on;
                laminarShear    on;
                eddyCapture     on;
                wakeEntrainment on;
                // Packing factor CPack = PMax/(PMax - alpha) saturates at CPackMax (default 1e5)
                // wherever alpha.gas > PMax, i.e. in the continuous-gas freeboard, and the
                // resulting collision rates diverge within ~10 steps. Melt holdups stay below
                // 0.3 (CPack < 1.6), so bounding it at 2 leaves the melt physics unchanged.
                CPackMax        2;
            }
        );
        binaryBreakupModels
        (
            Liao
            {
                turbulence          on;
                laminarShear        on;
                turbulentShear      on;
                interfacialFriction on;
            }
        );
        breakupModels
        (
        );"""
    else:
        models = """
        coalescenceModels
        (
        );
        binaryBreakupModels
        (
        );
        breakupModels
        (
        );"""
    text, n = re.subn(r"(bubbles\s*\{\s*continuousPhase\s+metal;).*?(\n    \})",
                      lambda m: m.group(1) + models + m.group(2), text, count=1, flags=re.S)
    assert n == 1
    return text


def momentum_transfer(text, level, W):
    lift = """lift
{
    gas_dispersedIn_metal
    {
        type            Tomiyama;
        aspectRatio
        {
            type            Wellek;
        }
    }

    metal_dispersedIn_gas
    {
        type            none;
    }
}"""
    wl = f"""wallLubrication
{{
    gas_dispersedIn_metal
    {{
        type            TomiyamaBounded;   // Tomiyama with y >= yMinFactor d (libwallLubricationBounded)
        Cwd             {fmt(W)};   // column width (the model's D)
        yMinFactor      0.5;   // the correlation holds for bubble centres >= d/2 from the wall; unbounded,
                               // the 1/y^2 force is mesh dependent and blows up the free surface on cells < d
    }}

    metal_dispersedIn_gas
    {{
        type            none;
    }}
}}"""
    if level == "lam":
        td = "turbulentDispersion\n{\n    gas_dispersedIn_metal\n    {\n        type            none;\n    }\n\n    metal_dispersedIn_gas\n    {\n        type            none;\n    }\n}"
    else:
        td = """turbulentDispersion
{
    gas_dispersedIn_metal
    {
        type            Burns;
        sigma           0.9;
    }

    metal_dispersedIn_gas
    {
        type            none;
    }
}"""
    for key, new in (("lift", lift), ("wallLubrication", wl), ("turbulentDispersion", td)):
        text, n = re.subn(r"\n" + key + r"\s*\{\s*\}", "\n" + new, text, count=1)
        assert n == 1, key
    return text


def momentum_transport_metal(level):
    h = HEADER.format(cls="dictionary", loc="constant", obj="momentumTransport.metal")
    if level == "lam":
        return h + "\nsimulationType  laminar;\n"
    return h + """
simulationType  RAS;

RAS
{
    model           kOmegaSSTBIT;
    turbulence      on;
    printCoeffs     on;

    kOmegaSSTBITCoeffs
    {
        dispersedPhases (gas);
    }
}
"""


# ----------------------------------------------------------------------------- system/
def functions(level, W):
    xc = W / 2
    zc = DEPTH / 2
    nx = int(round(W / DX))
    rans = level != "lam"
    turb = " k.metal omega.metal nut.metal" if rans else ""
    probe_fields = "alpha.gas alpha.solid U.gas U.metal d.gas" + (" k.metal" if rans else "")
    line_fields = ("p alpha.gas alpha.metal alpha.solid U.gas U.metal d.gas d.solid "
                   "CH4.gas H2.gas Ar.gas" + turb)
    probes = [(xc, 0.3), (xc, 0.6), (xc, 0.9), (xc + 0.025, 0.6), (0.0125, 0.6)]
    probe_list = "\n".join(f"        ({fmt(x)} {fmt(y)} {fmt(zc)})" for x, y in probes)
    lines = ""
    for y in (0.25, 0.50, 0.75, 1.00, 1.10):
        tag = f"y{int(round(y * 100)):03d}"
        lines += f"""
        {tag}
        {{
            type    lineUniform;
            axis    x;
            start   ({fmt(DX/2)} {fmt(y)} {fmt(zc)});
            end     ({fmt(W - DX/2)} {fmt(y)} {fmt(zc)});
            nPoints {nx};
        }}"""
    avg_fields = ["alpha.gas", "alpha.solid", "d.gas", "CH4.gas", "H2.gas", "Ar.gas", "U.gas"]
    avg = "\n".join(f"            {f} {{ mean on; prime2Mean off; base time; }}" for f in avg_fields)
    avg += "\n            U.metal { mean on; prime2Mean on; base time; }"
    if rans:
        avg += "\n            k.metal { mean on; prime2Mean off; base time; }"
    melt = f"(-0.001 -0.001 -0.001) ({fmt(W + 0.001)} {fmt(HMELT)} {fmt(DEPTH + 0.001)})"
    mean_fields = ("alphaMean.gas alphaMean.solid dMean.gas CH4Mean.gas H2Mean.gas ArMean.gas "
                   "UMean.gas UMean.metal UPrime2Mean.metal" + (" kMean.metal" if rans else ""))
    mean_lines = ""
    for j in range(1, 23):
        y = 0.05 * j
        mean_lines += f"""
        y{int(round(y * 100)):03d}
        {{
            type    lineUniform;
            axis    x;
            start   ({fmt(DX/2)} {fmt(y)} {fmt(zc)});
            end     ({fmt(W - DX/2)} {fmt(y)} {fmt(zc)});
            nPoints {nx};
        }}"""
    tavg = fmt(TAVG)
    return HEADER.format(cls="dictionary", loc="system", obj="functions") + f"""
// Probes: plume centre (centre strip) at three heights, beside the plume, near the wall
probes
{{
    type            probes;
    libs            ("libsampling.so");
    writeControl    runTime;
    writeInterval   0.05;
    fields          ({probe_fields});
    probeLocations
    (
{probe_list}
    );
    writeLocations  true;
}}

// Axial profile through the centre strip
axialProfiles
{{
    type                sets;
    libs                ("libsampling.so");
    writeControl        runTime;
    writeInterval       0.5;
    interpolationScheme cellPoint;
    setFormat           raw;
    fields              ({line_fields});
    sets
    (
        axis
        {{
            type    lineUniform;
            axis    y;
            start   ({fmt(xc)} 0.0 {fmt(zc)});
            end     ({fmt(xc)} {fmt(H - 0.001)} {fmt(zc)});
            nPoints {NY};
        }}
    );
}}

// Lateral profiles across the full width (gas fluxes / conversion at y = 1.10 m)
lateralProfiles
{{
    type                sets;
    libs                ("libsampling.so");
    writeControl        runTime;
    writeInterval       0.25;
    interpolationScheme cell;
    setFormat           raw;
    fields              ({line_fields});
    sets
    ({lines}
    );
}}

// Time-averaged fields on horizontal lines every 0.05 m (width-averaged axial profiles);
// the last write contains the average over [TAVG, endTime]
meanProfiles
{{
    type                sets;
    libs                ("libsampling.so");
    startTime           {tavg};
    writeControl        writeTime;
    interpolationScheme cell;
    setFormat           raw;
    fields              ({mean_fields});
    sets
    ({mean_lines}
    );
}}

// Melt-region averages (holdup, solid, turbulence) and gas-weighted averages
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
    fields          (alpha.gas alpha.solid{" k.metal" if rans else ""});
}}

meltGasWeighted
{{
    $meltAverage;
    operation       volAverage;
    weightField     alpha.gas;
    fields          (d.gas CH4.gas H2.gas Ar.gas);
}}

// Bubble size distribution in the melt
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

// Time averages over the statistically steady period
fieldAverage
{{
    type            fieldAverage;
    libs            ("libfieldFunctionObjects.so");
    startTime       {fmt(TAVG)};
    writeControl    writeTime;
    fields
    (
{avg}
    );
}}

// Floor on all phase fractions (prevents the singular energy equation when the
// residual metal drains from a freeboard cell; playbook fix #9)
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


def decompose_par_dict(nxy):
    nx, ny = nxy
    return HEADER.format(cls="dictionary", loc="system", obj="decomposeParDict") + f"""
numberOfSubdomains {nx * ny};

method          simple;

simpleCoeffs
{{
    n           ({nx} {ny} 1);
}}
"""


ALLRUN = """#!/bin/sh
# {name}: W = {W} m, j_g = {jg} m/s, physics level {level}
# Run on a Rocks compute node through runCase.sh (OpenFOAM-13 sourced there):
#   qsub runCase.sh
cd "${{0%/*}}" || exit 1
. "$WM_PROJECT_DIR/bin/tools/RunFunctions"

nProc=$(getNumberOfProcessors)

if [ ! -d processor0 ] && [ ! -f log.foamRun ]; then
    # restore uniform alpha/T before meshing (playbook: stale nonuniform lists)
    for f in alpha.gas alpha.metal alpha.solid T.gas T.metal T.solid; do
        cp 0/$f.orig 0/$f
    done
    runApplication blockMesh
    runApplication checkMesh
    runApplication setFields
    runApplication decomposePar
    mpirun -np $nProc foamRun -parallel > log.foamRun 2>&1
else
    # restart/extend from the latest time (raise endTime first to extend a finished run)
    foamDictionary -entry startFrom -set latestTime system/controlDict > /dev/null
    [ -d processor0 ] || runApplication -o decomposePar -latestTime
    mpirun -np $nProc foamRun -parallel >> log.foamRun 2>&1
fi

runApplication -o reconstructPar -newTimes
rm -rf processor*
"""

RUNCASE = """#$ -S /bin/sh
#$ -cwd                 # run in current working directory
#$ -j y
#$ -N {job}             # Name of job
#$ -pe mpich {np}       # all ranks on one node ($pe_slots)
#$ -P OzelGroup
#$ -l h=!(compute-0-0.local|compute-0-1.local|compute-0-2.local)   # old nodes 0-0/1/2

# Libraries
source ~/.bashrc

# Source OF13 (+ custom libs in $FOAM_USER_LIBBIN: phaseSpecificSurfaceReactions, kOmegaSSTBIT)
export MPI_ROOT=/usr/local
export MPI_ARCH_FLAGS="-DOMPI_SKIP_MPICXX"
export MPI_ARCH_INC="-isystem $MPI_ROOT/include"
export MPI_ARCH_LIBS="-L$MPI_ROOT/lib -lmpi"
source /home/ao57/OpenFOAM/OpenFOAM-13/etc/bashrc

# Case folder
caseFolder=$PWD
caseFolderName=$(echo $caseFolder | awk -F "/" '{{print $(NF-1)""$NF}}')

# Go to tmp folder
cd /tmp
if [ ! -d $USER ]; then
  mkdir $USER
fi
cd $USER
if [ -d $caseFolderName ]; then
  rm -rf $caseFolderName
fi
mkdir $caseFolderName
rsync -a $caseFolder/ ./$caseFolderName/

# Go to case folder
cd $caseFolderName
echo "host $(hostname), case /tmp/$USER/$caseFolderName, start $(date)"

# Run case
./Allrun

# Copy back and remove folder on node
cd ..
rsync -uavz ./$caseFolderName/ $caseFolder/
rm -rf $caseFolderName
echo "end $(date)"
"""


# ----------------------------------------------------------------------------- driver
def make_case(wname, fname, level, end_time, suffix=""):
    W = WIDTHS[wname]
    jg, Uin, alpha0 = FLUXES[fname]
    name = f"q2D_{wname}_{fname}_{level}{suffix}"
    case = OUT / name
    if case.exists():
        shutil.rmtree(case)
    case.mkdir(parents=True)
    for d in ("constant", "system", "0"):
        (case / d).mkdir()

    # constant/ (no mesh)
    for f in (TEMPLATE / "constant").iterdir():
        if f.is_file():
            shutil.copy2(f, case / "constant" / f.name)
    pp = case / "constant/phaseProperties"
    pp.write_text(phase_properties(pp.read_text(), level))
    mt = case / "constant/momentumTransfer"
    mt.write_text(momentum_transfer(mt.read_text(), level, W))
    (case / "constant/momentumTransport.metal").write_text(momentum_transport_metal(level))

    # system/
    for f in ("controlDict", "fvSchemes", "fvSolution", "fvConstraints", "setFieldsDict"):
        shutil.copy2(TEMPLATE / "system" / f, case / "system" / f)
    fs = case / "system/fvSchemes"   # wall lubrication needs wall normals
    fs.write_text(re.sub(r"nRequired\s+no;", "nRequired       yes;", fs.read_text()))
    (case / "system/blockMeshDict").write_text(block_mesh(W))
    (case / "system/functions").write_text(functions(level, W))
    (case / "system/decomposeParDict").write_text(decompose_par_dict(NPROC[wname]))

    cd = case / "system/controlDict"
    t = cd.read_text()
    for key, val in (("endTime", fmt(end_time)), ("writeInterval", "2"), ("writeFormat", "binary"),
                     ("maxDeltaT", "0.01")):
        t, n = re.subn(r"\n" + key + r"\s+[^;]*;", f"\n{key:<16}{val};", t, count=1)
        assert n == 1, key
    cd.write_text(t)

    fc = case / "system/fvConstraints"
    t = fc.read_text()
    t, n = re.subn(r"\(-0\.01 1\.14 -0\.01\) \(0\.11 1\.45 0\.02\)",
                   f"(-0.01 1.14 -0.01) ({fmt(W + 0.01)} 1.45 0.02)", t)
    assert n == 2
    fc.write_text(t)

    sf = case / "system/setFieldsDict"
    t = sf.read_text()
    t, n = re.subn(r"box\s+\(0 0 0\) \(0\.10 1\.15 0\.01\);",
                   f"box     (0 0 0) ({fmt(W)} {fmt(HMELT)} {fmt(DEPTH)});", t)
    assert n == 1
    t = re.sub(r"(meltRegion.*?alpha\.gas\s+)[^;]*;", lambda m: m.group(1) + fmt(alpha0) + ";", t,
               count=1, flags=re.S)
    t = re.sub(r"(meltRegion.*?alpha\.metal\s+)[^;]*;", lambda m: m.group(1) + fmt(1 - alpha0 - 1e-8) + ";",
               t, count=1, flags=re.S)
    sf.write_text(t)

    # 0/
    alpha_in = jg * PITCH / (WS * Uin)  # alpha_in U_in WS = j_g PITCH (per strip)
    for f in sorted((TEMPLATE / "0").iterdir()):
        n = f.name
        if not f.is_file() or re.match(r"f(\d+|Default)\.gas$", n):
            continue
        if n in ("alpha.gas", "alpha.metal", "alpha.solid", "T.gas", "T.metal", "T.solid"):
            continue  # restored from .orig by Allrun
        t = add_bottom_wall(f.read_text())
        if n == "alpha.gas.orig":
            t = set_patch_value(t, "inlet", f"uniform {fmt(alpha_in)}")
        elif n == "alpha.metal.orig":
            t = set_patch_value(t, "inlet", f"uniform {fmt(1 - alpha_in - 1e-8)}")
        elif n == "U.gas":
            t = set_patch_value(t, "inlet", f"uniform (0 {fmt(Uin)} 0)")
        (case / "0" / n).write_text(t)
    for k in range(len(GAS_GROUPS)):
        val = 1 if k == I_INLET else 0
        (case / "0" / f"f{k}.gas").write_text(f_gas(f"f{k}.gas", val))
    (case / "0/fDefault.gas").write_text(f_gas("fDefault.gas", 0))

    # scripts
    (case / "Allrun").write_text(ALLRUN.format(name=name, W=W, jg=jg, level=level))
    (case / "Allrun").chmod(0o755)
    np = NPROC[wname][0] * NPROC[wname][1]
    job = f"{wname}{'d' if fname == 'jg0p575' else 'h'}{level}{suffix.replace('_', '')}"
    (case / "runCase.sh").write_text(RUNCASE.format(job=job, np=np))
    print(f"{name:32s} W={W:.2f} nStrips={int(round(W / PITCH))} alpha_in={alpha_in:.4f} "
          f"U_in={Uin} np={np}")
    return case


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default="", help="generate only names containing this substring")
    ap.add_argument("--endTime", type=float, default=40.0)
    ap.add_argument("--groupsPerDoubling", type=int, default=3,
                    help="bubble size groups per doubling of diameter (3: 12 groups; 9: 34 groups)")
    a = ap.parse_args()
    set_gas_groups(a.groupsPerDoubling)
    suffix = "" if a.groupsPerDoubling == 3 else f"_sg{a.groupsPerDoubling}"
    for wname in WIDTHS:
        for fname in FLUXES:
            for level in LEVELS:
                name = f"q2D_{wname}_{fname}_{level}{suffix}"
                if (name == a.only[1:]) if a.only.startswith("^") else (a.only in name):
                    make_case(wname, fname, level, a.endTime, suffix)


if __name__ == "__main__":
    main()
