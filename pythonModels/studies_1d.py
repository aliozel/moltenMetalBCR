#!/usr/bin/env python3
"""1D reduced-order model studies for the CES revision (writes pgfplots tables to manuscriptCES/data).

1. 1065 C comparison with Upham et al. (2017): same 10 sccm feed, so j_g scales with T.
2. Injected bubble diameter (surface-to-volume ratio 6/d_b) versus outlet conversion.
3. Surface-rate constant k_s scaled by 0.8-1.2 (sensitivity of the predicted conversion to the
   kinetic constant fitted together with an interfacial-area closure).
"""
import functools
import importlib.util
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "manuscriptCES" / "data"
REF = HERE.parent / "CatalanRezaeiData"

spec = importlib.util.spec_from_file_location("crm", HERE / "catalan_1d_reactor.py")
crm = importlib.util.module_from_spec(spec)
sys.modules["crm"] = crm
spec.loader.exec_module(crm)
KIN = crm.Kinetics


def run(**over):
    ks_scale = over.pop("ks_scale", 1.0)
    args = crm.build_parser().parse_args([])
    for k, v in over.items():
        setattr(args, k, v)
    crm.Kinetics = functools.partial(KIN, surface_a=KIN.surface_a * ks_scale)
    try:
        fields, states = crm.run_model(args)
    finally:
        crm.Kinetics = KIN
    return fields


def outlet(fields):
    f = fields[-1]
    a_mean = sum(x.interfacial_area for x in fields) / len(fields)
    return f.conversion * 100, f.alpha_g, a_mean


def write(path, header, rows):
    with open(path, "w") as o:
        o.write(header + "\n")
        for r in rows:
            o.write(" ".join(f"{v:.6g}" for v in r) + "\n")


def main():
    T0, T1 = 1313.15, 1338.15
    jg0 = 5.75e-4
    # 1. 1065 C profile
    f1065 = run(temperature=T1, superficial_velocity=jg0 * T1 / T0)
    def prof_row(x):
        return (x.z, x.pressure / 1000, 1000 * x.superficial_velocity, x.alpha_g, x.interfacial_area,
                100 * x.conversion, 1000 * 6 * x.alpha_g / x.interfacial_area)
    write(DATA / "model1d_profiles_1065.dat", "z p_kPa jg_mms alpha a_1m conv_pct dvs_mm",
          [prof_row(x) for x in f1065[::10]] + [prof_row(f1065[-1])])
    rows = []
    for line in (REF / "catalan_fig3A_upham_exp1065.dat").read_text().splitlines():
        if line.strip() and not line.startswith("#"):
            rows.append(tuple(float(v) for v in line.split()))
    write(DATA / "upham2017_conv1065.dat", "z X_pct", rows)
    rows = []
    for line in (REF / "catalan_fig3A_catalan1065.dat").read_text().splitlines():
        if line.strip() and not line.startswith("#"):
            rows.append(tuple(float(v) for v in line.split()))
    write(DATA / "catalan2022_conv1065.dat", "z X_pct", rows)
    X1040 = outlet(run())[0]
    X1065 = 100 * f1065[-1].conversion
    print(f"outlet conversion: 1040 C {X1040:.1f} %, 1065 C {X1065:.1f} %")

    # 2. bubble diameter sweep (surface reaction on / off)
    rows = []
    for db_mm in (4, 5, 6, 7, 8.09, 9, 10, 12, 14):
        Xs, al, am = outlet(run(bubble_diameter=db_mm * 1e-3))
        Xn = outlet(run(bubble_diameter=db_mm * 1e-3, surface_reaction="off"))[0]
        rows.append((db_mm, 6 / db_mm * 1e3, Xs, Xn, 100 * al, am))
        print(f"d_b {db_mm:5.2f} mm: X {Xs:5.1f} % (no surface {Xn:5.1f} %), alpha_out {al:.4f}, a_mean {am:.2f}")
    write(DATA / "model1d_db_sensitivity.dat", "db_mm s2v_1m X_pct Xnoncat_pct alpha_out_pct a_mean_1m", rows)

    # 3. k_s sensitivity
    rows = []
    for s in (0.6, 0.8, 0.9, 1.0, 1.1, 1.2, 1.5):
        Xs = outlet(run(ks_scale=s))[0]
        rows.append((s, Xs))
        print(f"k_s x {s:.2f}: X {Xs:.1f} %")
    write(DATA / "model1d_ks_sensitivity.dat", "ks_scale X_pct", rows)


if __name__ == "__main__":
    main()
