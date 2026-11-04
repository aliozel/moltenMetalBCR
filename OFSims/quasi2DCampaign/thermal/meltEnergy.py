#!/usr/bin/env python3
"""Steady temperature field of the melt on the time-averaged flow of a BCR simulation (step 1 of the
heat-supply analysis).

The melt temperature develops on a time scale of 1e2-1e3 s, far longer than the simulated 40 s, so the
energy balance of the melt is solved to steady state on the time-averaged hydrodynamics:

    alpha_l U_l . grad(theta) = div(alpha_l D_eff grad(theta)) + Q/(rho c)_l,    theta = T - T_w,

with U_l = UMean.metal, alpha_l = 1 - alphaMean.gas, D_eff = kappa/(rho c) + nu_t/Pr_t (+ an optional
dispersion by the resolved fluctuations, C_res sqrt(k_res) D), and the reaction heat sink
Q = -dH_r (r_surface + alpha_g r_bulk) averaged over the written snapshots of the averaging window,
from the same rate laws as constant/reactions.gas. theta = 0 on the walls and inlets (heated walls and
preheated feed), zero gradient on the outlet. The source case is not modified: a thermal case with
links to its mesh and time directories is built under thermal/runs/.

usage: python3 meltEnergy.py CASE [--time 40] [--window 20] [--kappa 20] [--rhoCp 1.78e6] [--Prt 0.85]
                             [--Cres 0] [--bottom heated|adiabatic] [--tag NAME] [--dH 92.02e6]
"""
import argparse
import os
import re
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
HOST_ROOT, VM_ROOT = str(Path.home()), "/home/ubuntu"   # multipass mount of the home directory

CODE = r"""
const fvMesh& m = mesh();
const word tn = m.time().name();
const scalar Tw = @TW@, rhoCp = @RHOCP@, kappa = @KAPPA@, Prt = @PRT@, Cres = @CRES@, Dcol = @DCOL@;
const scalar dH = @DH@;                          // reaction enthalpy, J/kmol
const scalar As = @AS@, bs = @BS@, Tas = @TAS@;  // surface reaction (rate per m2 of interface: ks a c)
const scalar Af = @AF@, bf = @BF@, Taf = @TAF@, nf = @NF@;  // bulk, forward
const scalar Arv = @AR@, brv = @BR@, Tarv = @TAR@;          // bulk, reverse
const wordList snaps(@SNAPS@);
const wordHashSet adiabatic(@ADIAB@);
const scalar Ru = 8314.462618, WCH4 = 16.043, WH2 = 2.01588, WAr = 39.948, WC = 12.011;

auto rd = [&](const word& name, const word& inst)
{
    return tmp<volScalarField>
    (
        new volScalarField
        (
            IOobject(name, inst, m, IOobject::MUST_READ, IOobject::NO_WRITE, false), m
        )
    );
};

// ---- reaction rates (kmol/m3/s per mixture volume), averaged over the snapshots
scalarField rS(m.nCells(), 0), rB(m.nCells(), 0), nutSum(m.nCells(), 0);
label nNut = 0;
forAll(snaps, si)
{
    const word& s = snaps[si];
    tmp<volScalarField> ta(rd("alpha.gas", s)), tp(rd("p", s)), tT(rd("T.gas", s)), td(rd("d.gas", s));
    tmp<volScalarField> t1(rd("CH4.gas", s)), t2(rd("H2.gas", s)), t3(rd("Ar.gas", s)), t4(rd("C_s.gas", s));
    tmp<volScalarField> tl(rd("alpha.metal", s));
    const scalarField& a = ta().primitiveField();
    const scalarField& al = tl().primitiveField();
    const scalarField& p = tp().primitiveField();
    const scalarField& T = tT().primitiveField();
    const scalarField& d = td().primitiveField();
    const scalarField& Y1 = t1().primitiveField();
    const scalarField& Y2 = t2().primitiveField();
    const scalarField& Y3 = t3().primitiveField();
    const scalarField& Y4 = t4().primitiveField();
    forAll(a, ci)
    {
        // the surface-reaction library uses Av/alpha_g = 6/d wherever there is gas, also in the
        // freeboard; only the reaction in the melt (metal continuous) is a heat sink of the melt
        if (al[ci] < 0.5) continue;
        const scalar Wm = 1.0/max(Y1[ci]/WCH4 + Y2[ci]/WH2 + Y3[ci]/WAr + Y4[ci]/WC, small);
        const scalar rho = p[ci]*Wm/(Ru*T[ci]);
        const scalar cCH4 = max(rho*Y1[ci]/WCH4, 0.0), cH2 = max(rho*Y2[ci]/WH2, 0.0);
        const scalar ks = As*pow(T[ci], bs)*exp(-Tas/T[ci]);
        const scalar kf = Af*pow(T[ci], bf)*exp(-Taf/T[ci]);
        const scalar kr = Arv*pow(T[ci], brv)*exp(-Tarv/T[ci]);
        rS[ci] += ks*6*a[ci]/max(d[ci], small)*cCH4/snaps.size();
        rB[ci] += a[ci]*(kf*pow(cCH4, nf) - kr*sqr(cH2))/snaps.size();
    }
    IOobject nutIO("nut.metal", s, m, IOobject::MUST_READ);
    if (nutIO.headerOk())
    {
        nutSum += rd("nut.metal", s)().primitiveField();
        nNut++;
    }
}
const scalarField r(rS + rB);

// ---- time-averaged hydrodynamics
tmp<volScalarField> taGM(rd("alphaMean.gas", tn));
volScalarField alphaL("alphaL", max(1 - taGM(), dimensionedScalar(dimless, 0)));
const volVectorField UM
(
    IOobject("UMean.metal", tn, m, IOobject::MUST_READ, IOobject::NO_WRITE, false), m
);
volScalarField kres
(
    IOobject("kres", tn, m, IOobject::NO_READ, IOobject::NO_WRITE, false),
    m, dimensionedScalar(sqr(dimVelocity), 0)
);
IOobject rIO("UPrime2Mean.metal", tn, m, IOobject::MUST_READ);
if (rIO.headerOk())
{
    const volSymmTensorField R
    (
        IOobject("UPrime2Mean.metal", tn, m, IOobject::MUST_READ, IOobject::NO_WRITE, false), m
    );
    kres = 0.5*tr(R);
}
volScalarField nutM
(
    IOobject("nutMean.metal", "meltEnergy", m, IOobject::NO_READ, IOobject::AUTO_WRITE, false),
    m, dimensionedScalar(sqr(dimLength)/dimTime, 0)
);
if (nNut)
{
    nutM.primitiveFieldRef() = nutSum/nNut;
}
volScalarField Deff
(
    IOobject("Deff", "meltEnergy", m, IOobject::NO_READ, IOobject::AUTO_WRITE, false),
    alphaL
   *(
        dimensionedScalar(sqr(dimLength)/dimTime, kappa/rhoCp) + nutM/Prt
      + Cres*sqrt(kres)*dimensionedScalar(dimLength, Dcol)
    )
  + dimensionedScalar(sqr(dimLength)/dimTime, 1e-6)
);
// mean(alpha_l)*mean(U_l) is not divergence-free (correlations, free surface): project it,
// div(phi0 - flux(chi)) = 0, with no correction on walls and inlets and chi = 0 on the outlet
const surfaceScalarField phi0("phi0", fvc::flux(alphaL*UM));
wordList chiTypes(m.boundary().size(), "zeroGradient");
forAll(m.boundary(), pi)
{
    const word& pt = m.boundary()[pi].type();
    if (pt == "empty" || pt == "wedge" || pt == "symmetryPlane" || pt == "symmetry") chiTypes[pi] = pt;
    else if (m.boundary()[pi].name() == "outlet") chiTypes[pi] = "fixedValue";
}
volScalarField chi
(
    IOobject("chi", tn, m, IOobject::NO_READ, IOobject::NO_WRITE, false),
    m, dimensionedScalar(dimVolume/dimTime/dimLength, 0), chiTypes
);
surfaceScalarField phi("phi", phi0);
{
    dictionary cd;
    cd.add("solver", "PCG");
    cd.add("preconditioner", "DIC");
    cd.add("tolerance", 1e-14);
    cd.add("relTol", 0.0);
    cd.add("maxIter", 50000);
    for (int corr = 0; corr < 3; corr++)
    {
        fvScalarMatrix chiEqn(fvm::laplacian(chi) == fvc::div(phi0));
        chiEqn.solve(cd);
        if (corr == 2) phi = phi0 - chiEqn.flux();
    }
}
Info<< "meltEnergy: |div phi0| " << gSum(mag(fvc::div(phi0))().primitiveField()*m.V())
    << " -> |div phi| " << gSum(mag(fvc::div(phi))().primitiveField()*m.V())
    << " (sum |phi| " << gSum(mag(phi.primitiveField())) << ")" << endl;
const surfaceScalarField Df("Df", fvc::interpolate(Deff));

// ---- source and temperature deviation
volScalarField::Internal Sq
(
    IOobject("Sq", tn, m, IOobject::NO_READ, IOobject::NO_WRITE, false),
    m, dimensionedScalar(dimTemperature/dimTime, 0)
);
Sq.primitiveFieldRef() = -dH*r/rhoCp;

wordList types(m.boundary().size(), "fixedValue");
forAll(m.boundary(), pi)
{
    const word& pt = m.boundary()[pi].type();
    if (pt == "empty" || pt == "wedge" || pt == "symmetryPlane" || pt == "symmetry")
    {
        types[pi] = pt;
    }
    else if (adiabatic.found(m.boundary()[pi].name()))
    {
        types[pi] = "zeroGradient";
    }
}
volScalarField theta
(
    IOobject("thetaT", "meltEnergy", m, IOobject::NO_READ, IOobject::AUTO_WRITE, false),
    m, dimensionedScalar(dimTemperature, 0), types
);
dictionary sd;
sd.add("solver", "PBiCGStab");
sd.add("preconditioner", "DILU");
sd.add("tolerance", 1e-13);
sd.add("relTol", 0.0);
sd.add("maxIter", 50000);
for (int corr = 0; corr < 30; corr++)
{
    fvScalarMatrix TEqn(fvm::div(phi, theta, "div(phi,thetaT)") - fvm::laplacian(Df, theta) == Sq);
    const SolverPerformance<scalar> sp = TEqn.solve(sd);
    Info<< "meltEnergy: correction " << corr << " initial residual " << sp.initialResidual()
        << " iterations " << sp.nIterations() << endl;
    if (sp.initialResidual() < 1e-8) break;
}

// ---- diagnostics
const scalarField& V = m.V();
const scalarField& th = theta.primitiveField();
scalar Vm = 0, thV = 0, thMin = great, Qtot = 0, rTot = 0, rS_tot = 0, dRate = 0, thR = 0;
forAll(th, ci)
{
    Qtot += -dH*r[ci]*V[ci];
    rTot += r[ci]*V[ci];
    rS_tot += rS[ci]*V[ci];
    dRate += (rS[ci]*Tas + max(rB[ci], 0.0)*Taf)/sqr(Tw)*th[ci]*V[ci];
    thR += r[ci]*th[ci]*V[ci];
    if (alphaL[ci] > 0.5)
    {
        Vm += V[ci];
        thV += th[ci]*V[ci];
        thMin = min(thMin, th[ci]);
    }
}
OFstream os(m.time().path()/"meltEnergy.dat");
os  << "snapshots " << snaps.size() << nl << "nutSnapshots " << nNut << nl
    << "Tw " << Tw << nl << "rhoCp " << rhoCp << nl << "kappa " << kappa << nl << "Prt " << Prt << nl
    << "Cres " << Cres << nl
    << "reactionHeat_W " << Qtot << nl
    << "rateTotal_kmol_s " << rTot << nl << "surfaceFraction " << rS_tot/max(rTot, vSmall) << nl
    << "meltVolume_m3 " << Vm << nl
    << "thetaMeltMean_K " << thV/max(Vm, vSmall) << nl << "thetaMin_K " << thMin << nl
    << "thetaRateWeighted_K " << thR/max(rTot, vSmall) << nl
    << "relativeRateChange " << dRate/max(rTot, vSmall) << nl;
scalar qIn = 0;
forAll(theta.boundaryField(), pi)
{
    if (types[pi] != "fixedValue") continue;
    const scalarField qf(rhoCp*Df.boundaryField()[pi]*theta.boundaryField()[pi].snGrad());
    const scalarField& sf = m.magSf().boundaryField()[pi];
    const scalar Qp = sum(qf*sf);
    qIn += Qp;
    os  << "wall_" << m.boundary()[pi].name() << "_W " << Qp
        << " area_m2 " << sum(sf) << " meanFlux_Wm2 " << Qp/max(sum(sf), vSmall)
        << " maxFlux_Wm2 " << (qf.size() ? max(qf) : 0) << nl;
}
os  << "wallHeatIn_W " << qIn << nl;
Info<< "meltEnergy: reaction heat " << Qtot << " W, wall heat in " << qIn << " W, theta min " << thMin
    << " K, melt mean " << thV/max(Vm, vSmall) << " K, relative rate change " << dRate/max(rTot, vSmall)
    << endl;
volScalarField Q
(
    IOobject("Qreaction", "meltEnergy", m, IOobject::NO_READ, IOobject::AUTO_WRITE, false),
    m, dimensionedScalar(dimPower/dimVolume, 0), "zeroGradient"
);
Q.primitiveFieldRef() = -dH*r;
theta.write();
Deff.write();
nutM.write();
Q.write();
"""


def reaction_constants(case):
    s = (case / "constant/reactions.gas").read_text()

    def block(name):
        m = re.search(name + r"\s*\{(.*?)\n    \}", s, re.S)
        assert m, name
        return m.group(1)

    def num(b, key, sub=None):
        if sub:
            b = re.search(sub + r"\s*\{([^}]*)\}", b).group(1)
        return float(re.search(r"\b" + key + r"\s+([0-9.eE+-]+);", b).group(1))

    bulk, surf = block("decompositionInBubble"), block("decompositionAtSurface")
    nf = float(re.search(r'reaction\s+"CH4\^([0-9.]+)', bulk).group(1))
    return dict(AS=num(surf, "A"), BS=num(surf, "beta"), TAS=num(surf, "Ta"),
                AF=num(bulk, "A", "forward"), BF=num(bulk, "beta", "forward"), TAF=num(bulk, "Ta", "forward"),
                AR=num(bulk, "A", "reverse"), BR=num(bulk, "beta", "reverse"), TAR=num(bulk, "Ta", "reverse"),
                NF=nf)


def column_diameter(case):
    m = re.search(r"//\s*D = ([0-9.]+) m", (case / "system/blockMeshDict").read_text()) \
        if (case / "system/blockMeshDict").exists() else None
    return float(m.group(1)) if m else 0.3


def link(src, dst):
    if dst.is_symlink() or dst.exists():
        dst.unlink()
    dst.symlink_to(os.path.relpath(src, dst.parent))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("case")
    ap.add_argument("--time", default="40")
    ap.add_argument("--window", type=float, default=20.0)
    ap.add_argument("--kappa", type=float, default=20.0)
    ap.add_argument("--rhoCp", type=float, default=1.78e6)
    ap.add_argument("--Prt", type=float, default=0.85)
    ap.add_argument("--Cres", type=float, default=0.0)
    ap.add_argument("--Tw", type=float, default=1313.15)
    ap.add_argument("--dH", type=float, default=92.02e6)
    ap.add_argument("--bottom", choices=["heated", "adiabatic"], default="heated")
    ap.add_argument("--tag", default="")
    a = ap.parse_args()

    case = Path(a.case).resolve()
    tend = float(a.time)
    times = sorted((p.name for p in case.iterdir() if re.fullmatch(r"[0-9.eE+-]+", p.name) and p.is_dir()
                    and float(p.name) >= tend - a.window - 1e-9 and float(p.name) <= tend + 1e-9
                    and (p / "alpha.gas").exists()), key=float)
    assert times and abs(float(times[-1]) - tend) < 1e-9, f"no time {a.time} in {case}"
    run = HERE / "runs" / (case.name + (f"_{a.tag}" if a.tag else ""))
    (run / "system").mkdir(parents=True, exist_ok=True)
    (run / "constant").mkdir(exist_ok=True)
    link(case / "constant/polyMesh", run / "constant/polyMesh")
    for t in times[:-1]:
        link(case / t, run / t)
    last = run / times[-1]
    if last.is_symlink():
        last.unlink()
    last.mkdir(exist_ok=True)
    for f in (case / times[-1]).iterdir():
        link(f, last / f.name)

    adiab = ["outlet"] + (["bottomWall"] if a.bottom == "adiabatic" else [])
    code = CODE
    subs = dict(TW=a.Tw, RHOCP=a.rhoCp, KAPPA=a.kappa, PRT=a.Prt, CRES=a.Cres, DCOL=column_diameter(case),
                DH=a.dH, **reaction_constants(case))
    for k, v in subs.items():
        code = code.replace(f"@{k}@", repr(float(v)))
    code = code.replace("@SNAPS@", "{" + ", ".join(f'"{t}"' for t in times) + "}")
    code = code.replace("@ADIAB@", "{" + ", ".join(f'"{p}"' for p in adiab) + "}")
    hdr = "FoamFile\n{\n    format      ascii;\n    class       dictionary;\n    object      %s;\n}\n"
    (run / "system/controlDict").write_text(hdr % "controlDict" + f"""
application     none;
startFrom       latestTime;
startTime       0;
stopAt          endTime;
endTime         {times[-1]};
deltaT          1;
writeControl    timeStep;
writeInterval   1;
writeFormat     ascii;
writePrecision  10;
timeFormat      general;
timePrecision   10;
runTimeModifiable false;

functions
{{
    meltEnergy
    {{
        type            coded;
        libs            ("libutilityFunctionObjects.so");
        name            meltEnergy;
        codeInclude
        #{{
            #include "volFields.H"
            #include "surfaceFields.H"
            #include "fvm.H"
            #include "fvc.H"
            #include "fvMatrices.H"
            #include "OFstream.H"
        #}};
        codeOptions
        #{{
            -I$(LIB_SRC)/finiteVolume/lnInclude \\
            -I$(LIB_SRC)/meshTools/lnInclude
        #}};
        codeLibs
        #{{
            -lfiniteVolume \\
            -lmeshTools
        #}};
        codeExecute
        #{{
{code}
        #}};
    }}
}}
""")
    (run / "system/fvSchemes").write_text(hdr % "fvSchemes" + """
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,thetaT) bounded Gauss linearUpwind grad(thetaT); }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
fluxRequired { chi; }
""")
    (run / "system/fvSolution").write_text(hdr % "fvSolution" + "\nsolvers {}\n")
    (run / "meltEnergy.dat").unlink(missing_ok=True)
    vm_run = str(run).replace(HOST_ROOT, VM_ROOT)
    cmd = (f"source /opt/openfoam13/etc/bashrc >/dev/null 2>&1; cd {vm_run} && "
           f"foamPostProcess -time {times[-1]} > log.meltEnergy 2>&1; echo exit=$?")
    out = subprocess.run(["multipass", "exec", "openfoam", "--", "bash", "-c", cmd],
                         capture_output=True, text=True).stdout.strip()
    print(f"{case.name}: snapshots {times}, {out}")
    dat = run / "meltEnergy.dat"
    if dat.exists():
        print(dat.read_text())
    else:
        print((run / "log.meltEnergy").read_text()[-3000:])


if __name__ == "__main__":
    main()
