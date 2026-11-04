#!/usr/bin/env python3
"""Carbon population balance (nucleation of primary particles + turbulent aggregation) on the developed 3D flow of
D = 0.30 m at the higher gas velocity: restarts from the 80-s state of the campaign cases with the solid size grid
replaced by N groups from the primary size d_min to 10.24 mm (volume ratio two), all deposited carbon nucleating at
d_min (distributionSizeGroup) and the Adachi-Stuart-Fokkink aggregation kernel. Five variants: complete model with
1 um primaries (base), laminar and BIT flow with 1 um, complete model with 0.1 and 10 um primaries.

Builds local overlays (carbonProto/overlay3D/<name>/...) and an assembly script for Rocks (the 80-s fields live
there only):
    python3 make3Dcarbon.py
    rsync -a --delete overlay3D rocks:/data/ao57/projects/BCR/quasi2DCampaign/carbon3D/
    ssh rocks 'cd /data/ao57/projects/BCR/quasi2DCampaign && bash carbon3D/overlay3D/assemble.sh'
    then qsub runCase.sh in every carbon3D/<name>
"""
import math
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
CASES3D = HERE.parent / "cases3D"
OUT = HERE / "overlay3D"
ROCKS = "/data/ao57/projects/BCR/quasi2DCampaign"
T0, T1 = 80, 85
DMAX = 1.024e-2
VARIANTS = [
    ("c3Dc_D300_jg11p5_BITCB_p1um", "c3D_D300_jg11p5_BITCB", 1e-6, "carbD300CB1um"),
    ("c3Dc_D300_jg11p5_lam_p1um", "c3D_D300_jg11p5_lam", 1e-6, "carbD300lam1um"),
    ("c3Dc_D300_jg11p5_BIT_p1um", "c3D_D300_jg11p5_BIT", 1e-6, "carbD300BIT1um"),
    ("c3Dc_D300_jg11p5_BITCB_p0p1um", "c3D_D300_jg11p5_BITCB", 1e-7, "carbD300CB0p1um"),
    ("c3Dc_D300_jg11p5_BITCB_p10um", "c3D_D300_jg11p5_BITCB", 1e-5, "carbD300CB10um"),
]
FUNCTIONS = """
// carbon population balance (restart at 80 s): melt averages and size distributions below and above the plane
carbonMelt
{
    type            volFieldValue;
    libs            ("libfieldFunctionObjects.so");
    writeControl    runTime;
    writeInterval   0.1;
    writeFields     false;
    select          cellZone;
    cellZone { type box; box (-0.16 -0.001 -0.16) (0.16 1.10 0.16); }
    operation       volAverage;
    fields          (alpha.solid);
}
carbonMeltSize
{
    $carbonMelt;
    weightField     alpha.solid;
    fields          (d.solid);
}
carbonSizeMelt
{
    type                populationBalanceSizeDistribution;
    libs                ("libmultiphaseEulerFunctionObjects.so");
    writeControl        runTime;
    writeInterval       0.5;
    populationBalance   particles;
    functionType        volumeConcentration;
    coordinateType      diameter;
    normalise           true;
    setFormat           raw;
    cellZone { type box; box (-0.16 -0.001 -0.16) (0.16 1.10 0.16); }
}
carbonSizeTop
{
    $carbonSizeMelt;
    cellZone { type box; box (-0.16 1.10 -0.16) (0.16 1.45 0.16); }
}
"""


def field(k, n, dmin):
    return f"""FoamFile
{{
    format      ascii;
    class       volScalarField;
    location    "{T0}";
    object      f{k}.solid;
}}

dimensions      [];

internalField   uniform {1 if k == 0 else 0};

boundaryField
{{
    inlet
    {{
        type            fixedValue;
        value           uniform {1 if k == 0 else 0};
    }}
    outlet
    {{
        type            zeroGradient;
    }}
    wall
    {{
        type            zeroGradient;
    }}
    bottomWall
    {{
        type            zeroGradient;
    }}
}}

sources
{{
    surfaceReactionDrivenPhaseChange
    {{
        type            distributionSizeGroup;     // nucleation of primary particles of d_min
        distribution
        {{
            type            fixedValue;
            value           {dmin:.1e};
        }}
    }}
}}
"""


def main():
    assemble = [f"#!/bin/bash\ncd {ROCKS} || exit 1\nmkdir -p carbon3D"]
    for name, src, dmin, job in VARIANTS:
        case = CASES3D / src
        n = int(math.ceil(3 * math.log2(DMAX / dmin))) + 1
        ds = [dmin * 2 ** (k / 3) for k in range(n)]
        assert abs(ds[-1] - DMAX) / DMAX < 0.02, ds[-1]
        o = OUT / name
        for d in ("constant", "system", str(T0)):
            (o / d).mkdir(parents=True, exist_ok=True)
        # phaseProperties: solid size grid, nucleation handled by the field sources, aggregation kernel
        txt = (case / "constant/phaseProperties").read_text()
        head, sep, tail = txt.partition("\nsolid\n{")
        assert sep
        groups = "sizeGroups\n        (\n" + "".join(f"           f{k} {{ dSph {d:.4e}; }}\n" for k, d in enumerate(ds)) + "        );"
        tail, n1 = re.subn(r"sizeGroups\s*\(.*?\);", lambda m: groups, tail, count=1, flags=re.S)
        comment = (f"        // Carbon population balance restarted at {T0} s on the developed flow: {n} groups from the\n"
                   f"        // primary size {dmin:.0e} m to {DMAX:.2e} m (volume ratio two). All deposited carbon nucleates\n"
                   "        // at the primary size (distributionSizeGroup sources on f*.solid) and the particles aggregate by\n"
                   "        // turbulent shear (Adachi-Stuart-Fokkink, particles below the Kolmogorov scale).\n")
        tail, n2 = re.subn(r"(shapeModel\s+spherical;\n)(?:\s*//[^\n]*\n)*", lambda m: m.group(1) + comment, tail, count=1)
        tail, n3 = re.subn(r"(particles\s*\{\s*continuousPhase\s+metal;\s*coalescenceModels\s*\()\s*(\);)",
                           r"\1\n            AdachiStuartFokkink {}   // turbulent aggregation, particles < Kolmogorov scale\n        \2",
                           tail, count=1)
        assert n1 == n2 == n3 == 1, (name, n1, n2, n3)
        (o / "constant/phaseProperties").write_text(head + sep + tail)
        # fvConstraints: positivity reset over the new groups
        txt = (case / "system/fvConstraints").read_text()
        txt, n4 = re.subn(r"(solidSizeGroupsPositive\s*\{\s*type\s+sizeGroupsPositive;\s*field\s+)f\d+\.solid;(\s*groups\s+)\([^)]*\);",
                          lambda m: f"{m.group(1)}f{n - 1}.solid;{m.group(2)}({' '.join(f'f{k}.solid' for k in range(n))});", txt, count=1)
        assert n4 == 1, name
        (o / "system/fvConstraints").write_text(txt)
        # functions and controlDict
        (o / "system/functions").write_text((case / "system/functions").read_text().rstrip("\n") + "\n" + FUNCTIONS)
        txt = (case / "system/controlDict").read_text()
        for k, v in (("endTime", str(T1)), ("writeInterval", "1")):
            txt, m = re.subn(r"\n" + k + r"\s+[^;]*;", f"\n{k:<16}{v};", txt, count=1)
            assert m == 1, k
        (o / "system/controlDict").write_text(txt)
        # job script
        txt = (case / "runCase.sh").read_text()
        txt, m = re.subn(r"#\$ -N \S+", f"#$ -N {job}", txt, count=1)
        assert m == 1
        (o / "runCase.sh").write_text(txt)
        # solid size-group fields at the restart: all carbon in the smallest group
        for k in range(n):
            (o / str(T0) / f"f{k}.solid").write_text(field(k, n, dmin))
        assemble.append(f"""
name={name}; src={src}; d=carbon3D/$name
rm -rf $d; mkdir -p $d/{T0}
cp -r cases3D/$src/constant cases3D/$src/system cases3D/$src/Allrun $d/
for f in cases3D/$src/{T0}/*; do b=$(basename $f); case $b in f[0-9]*.solid) ;; *) cp -r $f $d/{T0}/;; esac; done
cp -r carbon3D/overlay3D/$name/* $d/
echo "restart {T0} -> {T1} s with the carbon population balance (stub so that Allrun restarts)" > $d/log.foamRun
echo "assembled $d: $(ls $d/{T0} | grep -c solid) solid fields, $(grep -c dSph $d/constant/phaseProperties) size groups in phaseProperties" """)
        print(f"{name:34s} from {src}: {n} groups {ds[0]:.1e}..{ds[-1]:.3e} m, job {job}")
    (OUT / "assemble.sh").write_text("\n".join(assemble) + "\n")


if __name__ == "__main__":
    main()
