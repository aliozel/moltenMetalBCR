#!/usr/bin/env python3
"""Rocks port of meltEnergy.py for the 3D campaign (frozen-flow steady melt temperature, step 1 of the
heat-supply analysis). Rocks has no python3, so this script prepares everything locally:

  thermal/rocks/<case>/system/{controlDict,fvSchemes,fvSolution,lastTime}   staged dictionaries (coded FO)
  thermal/rocks/setup_links.sh    creates thermal/runs/<case> on Rocks with links to the campaign case
  thermal/rocks/runThermal.sh     SGE job (serial) running foamPostProcess in every run directory

then:  rsync -a thermal/rocks rocks:/data/ao57/projects/BCR/quasi2DCampaign/thermal/
       ssh rocks 'cd /data/ao57/projects/BCR/quasi2DCampaign && bash thermal/rocks/setup_links.sh && cd thermal/rocks && qsub runThermal.sh'

Differences from meltEnergy.py: (i) the statistics window can start after the averaging start t0 (D100 low flux:
100-148 s after the plume break-up) - the running means M(tn) and M(t1) are combined as
((tn - t0) M(tn) - (t1 - t0) M(t1))/(tn - t1); (ii) axial, radial and side-wall profiles of the solution are written
to meltEnergyProfiles.dat for the paper figure.
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import meltEnergy as me  # noqa: E402

CASES3D = HERE.parent / "cases3D"
ROCKS = "/data/ao57/projects/BCR/quasi2DCampaign"
STAGE = HERE / "rocks"
T0 = 40.0
MAIN = [f"c3D_D{D}_{jg}_{lev}" for D in (100, 300, 500) for jg in ("jg0p575", "jg11p5") for lev in ("lam", "BIT", "BITCB")]
LAB = ["c3D_upham_T1040_BITCB", "c3D_upham_T1065_BITCB"]
CASES = MAIN + LAB
HDR = "FoamFile\n{\n    format      ascii;\n    class       dictionary;\n    object      %s;\n}\n"

WINDOW_OLD = """// ---- time-averaged hydrodynamics
tmp<volScalarField> taGM(rd("alphaMean.gas", tn));
volScalarField alphaL("alphaL", max(1 - taGM(), dimensionedScalar(dimless, 0)));
const volVectorField UM
(
    IOobject("UMean.metal", tn, m, IOobject::MUST_READ, IOobject::NO_WRITE, false), m
);
"""
WINDOW_NEW = """// ---- time-averaged hydrodynamics over the window [t1, tn] of running means started at t0:
//      M_w = ((tn - t0) M(tn) - (t1 - t0) M(t1))/(tn - t1)   (t1 = 0: the means at tn are used as they are)
const scalar tnv = @TNV@, t1v = @T1V@, t0v = @T0V@;
const scalar w2 = (t1v > 0 ? (tnv - t0v)/(tnv - t1v) : 1.0), w1 = (t1v > 0 ? (t1v - t0v)/(tnv - t1v) : 0.0);
const word t1n = "@T1N@";
volScalarField aGM("aGM", w2*rd("alphaMean.gas", tn)());
if (w1 > 0) aGM -= w1*rd("alphaMean.gas", t1n)();
volScalarField alphaL("alphaL", max(1 - aGM, dimensionedScalar(dimless, 0)));
volVectorField UM
(
    IOobject("UMean.metal", tn, m, IOobject::MUST_READ, IOobject::NO_WRITE, false), m
);
if (w1 > 0)
{
    UM = w2*UM - w1*volVectorField(IOobject("UMean.metal", t1n, m, IOobject::MUST_READ, IOobject::NO_WRITE, false), m);
}
Info<< "meltEnergy: window weights w2 " << w2 << " w1 " << w1 << ", melt gas fraction "
    << gSum(aGM.primitiveField()*m.V()*pos(alphaL.primitiveField() - 0.5))/gSum(m.V()*pos(alphaL.primitiveField() - 0.5)) << endl;
"""
PROFILES = """
// ---- profiles for the paper: axial layers (melt mean and min of theta), radial bins at mid-height, side-wall flux
{
    const vectorField& C = m.C().primitiveField();
    const label nL = 23; const scalar dL = 0.05;
    scalarField LV(nL, 0), Lth(nL, 0), Lmin(nL, great), LQ(nL, 0);
    const label nR = 10; const scalar Rc = 0.5*Dcol;
    scalarField RV(nR, 0), Rth(nR, 0);
    forAll(th, ci)
    {
        if (alphaL[ci] <= 0.5) continue;
        const scalar y = C[ci].y(), rr = sqrt(sqr(C[ci].x()) + sqr(C[ci].z()));
        const label li = min(max(label(y/dL), label(0)), nL - 1);
        LV[li] += V[ci]; Lth[li] += th[ci]*V[ci]; Lmin[li] = min(Lmin[li], th[ci]); LQ[li] += -dH*r[ci]*V[ci];
        if (y > 0.50 && y < 0.65)
        {
            const label ri = min(label(rr/Rc*nR), nR - 1);
            RV[ri] += V[ci]; Rth[ri] += th[ci]*V[ci];
        }
    }
    OFstream op(m.time().path()/"meltEnergyProfiles.dat");
    op << "# axial layers (melt cells): y_mid thetaMean_K thetaMin_K meltVolume_m3 reactionHeat_W" << nl;
    for (label i = 0; i < nL; i++)
    {
        op << (i + 0.5)*dL << " " << (LV[i] > 0 ? Lth[i]/LV[i] : 0) << " " << (LV[i] > 0 ? Lmin[i] : 0)
           << " " << LV[i] << " " << LQ[i] << nl;
    }
    op << "# radial bins (0.50 < y < 0.65 m): r_mid/R thetaMean_K" << nl;
    for (label i = 0; i < nR; i++)
    {
        op << (i + 0.5)/nR << " " << (RV[i] > 0 ? Rth[i]/RV[i] : 0) << nl;
    }
    scalarField WA(12, 0), WQ(12, 0);
    forAll(theta.boundaryField(), pi)
    {
        const fvPatch& pp = m.boundary()[pi];
        if (types[pi] != "fixedValue" || pp.type() != "wall" || pp.name() == "bottomWall") continue;
        const scalarField qf(rhoCp*Df.boundaryField()[pi]*theta.boundaryField()[pi].snGrad());
        const scalarField& sf = m.magSf().boundaryField()[pi];
        const vectorField& Cf = pp.Cf();
        forAll(qf, fi)
        {
            const label bi = min(max(label(Cf[fi].y()/0.1), label(0)), label(11));
            WA[bi] += sf[fi]; WQ[bi] += qf[fi]*sf[fi];
        }
    }
    op << "# side-wall bands: y_mid meanFlux_Wm2 area_m2" << nl;
    for (label i = 0; i < 12; i++)
    {
        op << (i + 0.5)*0.1 << " " << (WA[i] > 0 ? WQ[i]/WA[i] : 0) << " " << WA[i] << nl;
    }
}
theta.write();"""


def times_for(name):
    if name.startswith("c3D_D100_jg0p575_"):
        return [str(t) for t in range(100, 149, 4)], "100"
    return [str(t) for t in range(40, 81, 4)], ""


def main():
    assert WINDOW_OLD in me.CODE, "meltEnergy.CODE changed; update WINDOW_OLD"
    code0 = me.CODE.replace(WINDOW_OLD, WINDOW_NEW).replace("\ntheta.write();", PROFILES, 1)
    assert PROFILES in code0
    links, jobs = [], []
    for name in CASES:
        case = CASES3D / name
        assert (case / "constant/reactions.gas").exists(), case
        times, t1 = times_for(name)
        run = STAGE / name
        (run / "system").mkdir(parents=True, exist_ok=True)
        code = code0
        subs = dict(TW=1313.15 if "T1065" not in name else 1338.15, RHOCP=1.78e6, KAPPA=20.0, PRT=0.85, CRES=0.0,
                    DCOL=me.column_diameter(case), DH=92.02e6, TNV=float(times[-1]), T1V=float(t1) if t1 else 0.0,
                    T0V=T0, **me.reaction_constants(case))
        for k, v in subs.items():
            code = code.replace(f"@{k}@", repr(float(v)))
        code = code.replace("@T1N@", t1).replace("@SNAPS@", "{" + ", ".join(f'"{t}"' for t in times) + "}")
        code = code.replace("@ADIAB@", '{"outlet"}')
        (run / "system/controlDict").write_text(HDR % "controlDict" + f"""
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
        (run / "system/fvSchemes").write_text(HDR % "fvSchemes" + """
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,thetaT) bounded Gauss linearUpwind grad(thetaT); }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
fluxRequired { chi; }
""")
        (run / "system/fvSolution").write_text(HDR % "fvSolution" + "\nsolvers {}\n")
        (run / "system/lastTime").write_text(times[-1] + "\n")
        last = times[-1]
        links.append(f"""
c={name}; run=thermal/runs/$c; src=cases3D/$c
[ -d $src/{last} ] || {{ echo "missing $src/{last}"; exit 1; }}
rm -rf $run; mkdir -p $run/constant $run/system $run/{last}
ln -s ../../../../cases3D/$c/constant/polyMesh $run/constant/polyMesh
for t in {' '.join(times[:-1])}; do ln -s ../../../cases3D/$c/$t $run/$t; done
for f in $src/{last}/*; do ln -s ../../../../cases3D/$c/{last}/$(basename $f) $run/{last}/$(basename $f); done
cp thermal/rocks/$c/system/* $run/system/
echo "linked $run ({len(times)} snapshots, last {last})" """)
        jobs.append(name)
    (STAGE / "setup_links.sh").write_text("#!/bin/bash\n# run on Rocks from the quasi2DCampaign directory\n"
                                         f"cd {ROCKS} || exit 1\n" + "\n".join(links) + "\n")
    (STAGE / "runThermal.sh").write_text(f"""#$ -S /bin/sh
#$ -cwd
#$ -j y
#$ -N thermal3D
#$ -P OzelGroup
#$ -l h=!(compute-0-0.local|compute-0-1.local|compute-0-2.local)

source ~/.bashrc
export MPI_ROOT=/usr/local
export MPI_ARCH_FLAGS="-DOMPI_SKIP_MPICXX"
export MPI_ARCH_INC="-isystem $MPI_ROOT/include"
export MPI_ARCH_LIBS="-L$MPI_ROOT/lib -lmpi"
source /home/ao57/OpenFOAM/OpenFOAM-13/etc/bashrc

echo "host $(hostname), start $(date)"
cd {ROCKS}/thermal/runs || exit 1
for c in {' '.join(jobs)}; do
  t=$(cat $c/system/lastTime)
  echo "== $c (time $t) $(date)"
  (cd $c && rm -rf dynamicCode meltEnergy && foamPostProcess -time $t > log.meltEnergy 2>&1; echo "exit $?";
   grep -E "meltEnergy: (window|reaction heat|\\|div)" log.meltEnergy)
done
echo "end $(date)"
""")
    print(f"staged {len(jobs)} cases in {STAGE}")


if __name__ == "__main__":
    main()
