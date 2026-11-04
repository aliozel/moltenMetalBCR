#!/usr/bin/env python3
"""LaTeX rows of the thermal table (section 4.5) from manuscriptCES/data/c3D/thermal_summary.dat."""
from pathlib import Path

DATA = Path(__file__).resolve().parents[3] / "manuscriptCES" / "data" / "c3D" / "thermal_summary.dat"
rows = [l.split() for l in DATA.read_text().splitlines() if l.strip()]
h = rows[0]
S = {r[0]: dict(zip(h, r)) for r in rows[1:]}
LEVEL = {"lam": "laminar", "BIT": "BIT", "BITCB": "BIT + C/B", "BITCB_T1040": r"\SI{1040}{\celsius}", "BITCB_T1065": r"\SI{1065}{\celsius}"}
order = [f"c3D_D{D}_{jg}_{lev}" for jg in ("jg0p575", "jg11p5") for D in (100, 300, 500) for lev in ("lam", "BIT", "BITCB")]
order += ["c3D_upham_T1040_BITCB", "c3D_upham_T1065_BITCB"]
last = None
for c in order:
    if c not in S:
        print(f"% missing {c}")
        continue
    r = S[c]
    jg, D, lev = r["jg_mms"], float(r["D_mm"]) / 1000, r["level"]
    jg_s = "" if jg == last else ("0.575" if float(jg) < 1 else "11.5")
    D_s = f"{D:.2f}" if (jg != last or lev == "lam") else ""
    last = jg
    Q = float(r["Q_W"])
    Qs = f"{Q:.1f}" if Q < 100 else f"{Q:.0f}"
    print(f"{jg_s:6s} & {D_s:5s} & {LEVEL[lev]:22s} & {Qs:>6s} & {float(r['q_side_Wm2']):6.0f} & {float(r['q_bottom_Wm2']):6.0f} & "
          f"{-float(r['theta_mean_K']):6.3f} & {-float(r['theta_min_K']):6.3f} & {float(r['dT_cond_centre_K']):5.2f} & "
          f"{-float(r['rate_change_pct']):5.2f} & {float(r['kappa_eff_ratio']):5.1f} \\\\")
