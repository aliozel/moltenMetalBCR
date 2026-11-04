#!/usr/bin/env python3
"""Rocks variant of makeCoupled.py: fully coupled non-isothermal continuation of c3D_D500_jg11p5_BITCB from its
80-s state, started from the steady frozen-flow temperature field (thermal/runs/<case>/meltEnergy/thetaT on Rocks).
Overlays are built locally from the local case set-up; the fields and thetaT are joined on Rocks by the assembly
script. The setTemperature pass (foamPostProcess with a coded function object) runs at the start of the job on the
node, before foamRun.

    python3 makeCoupledRocks.py
    rsync -a --delete coupledOverlay rocks:/data/ao57/projects/BCR/quasi2DCampaign/coupled3D/
    ssh rocks 'cd /data/ao57/projects/BCR/quasi2DCampaign && bash coupled3D/coupledOverlay/assemble.sh && cd coupled3D/<name> && qsub runCase.sh'
"""
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import makeCoupled as mc  # noqa: E402

CASES3D = HERE.parent / "cases3D"
OUT = HERE / "coupledOverlay"
ROCKS = "/data/ao57/projects/BCR/quasi2DCampaign"
SRC, NAME, JOB = "c3D_D500_jg11p5_BITCB", "c3Dt_D500_jg11p5_BITCB_coupled", "D500hCBcoupled"
T0, T1, YPIN = "80", 95.0, 1.17


def replace_block(s, name, body):
    s2, n = re.subn(r"\n" + name + r"\s*\{.*?\n\}", "\n" + name + "\n{\n" + body + "\n}", s, count=1, flags=re.S)
    assert n == 1, name
    return s2


def main():
    case = CASES3D / SRC
    o = OUT / NAME
    for d in ("constant", "system"):
        (o / d).mkdir(parents=True, exist_ok=True)
    # melt properties
    s = (case / "constant/physicalProperties.metal").read_text()
    s, n1 = re.subn(r"(\n\s*Cv\s+)[0-9.eE+-]+;", rf"\g<1>{mc.CP};   // Neumann-Kopp Ni-Bi (NEA 2007 Bi data)", s)
    s, n2 = re.subn(r"(\n\s*Pr\s+)[0-9.eE+-]+;", rf"\g<1>{mc.CP * mc.MU / mc.KAPPA:.6g};   // lambda = {mc.KAPPA} W/m/K", s)
    assert n1 == 1 and n2 == 1, (n1, n2)
    (o / "constant/physicalProperties.metal").write_text(s)
    # temperature constraints: gas and solid slaved to the metal everywhere, metal pinned only in the freeboard
    s = (case / "system/fvConstraints").read_text()
    s = replace_block(s, "fixedTemperatureGas",
                      "    type            fixedTemperature;\n    cellZone        all;\n    phase           gas;\n"
                      "    mode            lookup;   // thermally slaved to the melt\n    T               T.metal;")
    s = replace_block(s, "fixedTemperatureFreeboardSolid",
                      "    type            fixedTemperature;\n    cellZone        all;\n    phase           solid;\n"
                      "    mode            lookup;   // particles slaved to the melt\n    T               T.metal;")
    s, n = re.subn(r"(fixedTemperatureFreeboardMetal\s*\{.*?box\s+\(\S+) 1\.14 ", rf"\g<1> {YPIN} ", s, count=1, flags=re.S)
    assert n == 1
    (o / "system/fvConstraints").write_text(s)
    # reaction heat sink on the metal energy
    s = (case / "constant/fvModels").read_text()
    sink = mc.SINK.replace("@DH@", repr(mc.DH))
    s = re.sub(r"\n(// \*+ //\s*)$", "\n" + sink + r"\n\1", s, count=1) if re.search(r"// \*+ //\s*$", s) else s + sink
    (o / "constant/fvModels").write_text(s)
    # controlDict and monitors
    s = (case / "system/controlDict").read_text()
    for k, v in (("endTime", f"{T1:g}"), ("writeInterval", "5")):
        s, n = re.subn(r"\n" + k + r"\s+[^;]*;", f"\n{k:<16}{v};", s, count=1)
        assert n == 1, k
    (o / "system/controlDict").write_text(s)
    wf = re.search(r"\nwriteFormat\s+(\w+);", s).group(1)
    s = (case / "system/functions").read_text()
    s = re.sub(r"\n(// \*+ //\s*)$", "\n" + mc.MONITOR + r"\n\1", s, count=1) if re.search(r"// \*+ //\s*$", s) else s + mc.MONITOR
    (o / "system/functions").write_text(s)
    (o / "system/controlDict.setT").write_text(
        "FoamFile\n{\n    format      ascii;\n    class       dictionary;\n    object      controlDict;\n}\n"
        f"application none;\nstartFrom latestTime;\nstartTime 0;\nstopAt endTime;\nendTime {T0};\n"
        f"deltaT 1;\nwriteControl timeStep;\nwriteInterval 1;\nwriteFormat {wf};\nwritePrecision 10;\n"
        "timeFormat general;\ntimePrecision 10;\nrunTimeModifiable false;\nfunctions\n{\n"
        + mc.SETT.replace("@TW@", repr(mc.TW)) + "\n}\n")
    # Allrun: the setTemperature pass first (controlDict and functions swapped aside), then the usual restart branch
    s = (case / "Allrun").read_text()
    pass_ = f"""
if [ ! -f log.setTemperature ]; then
    mv system/functions system/functions.case; mv system/controlDict system/controlDict.case
    cp system/controlDict.setT system/controlDict
    foamPostProcess -time {T0} > log.setTemperature 2>&1
    rm system/controlDict; mv system/controlDict.case system/controlDict; mv system/functions.case system/functions
    grep "setTemperature:" log.setTemperature
    rm -f {T0}/thetaT
fi
"""
    s, n = re.subn(r"\nnProc=\$\(getNumberOfProcessors\)\n", "\nnProc=$(getNumberOfProcessors)\n" + pass_, s, count=1)
    assert n == 1
    (o / "Allrun").write_text(s)
    s = (case / "runCase.sh").read_text()
    s, n = re.subn(r"#\$ -N \S+", f"#$ -N {JOB}", s, count=1)
    assert n == 1
    (o / "runCase.sh").write_text(s)
    (OUT / "assemble.sh").write_text(f"""#!/bin/bash
cd {ROCKS} || exit 1
mkdir -p coupled3D
d=coupled3D/{NAME}; src=cases3D/{SRC}
th=thermal/runs/{SRC}/meltEnergy/thetaT
[ -f $th ] || {{ echo "missing $th (run the thermal job first)"; exit 1; }}
rm -rf $d; mkdir -p $d
cp -r $src/constant $src/system $d/
cp -r $src/{T0} $d/{T0}
cp $th $d/{T0}/thetaT
cp -r coupled3D/coupledOverlay/{NAME}/* $d/
echo "coupled non-isothermal continuation {T0} -> {T1:g} s (stub so that Allrun restarts)" > $d/log.foamRun
echo "assembled $d: $(ls $d/{T0} | wc -l) files at {T0} s"
""")
    print("overlay in", o)


if __name__ == "__main__":
    main()
