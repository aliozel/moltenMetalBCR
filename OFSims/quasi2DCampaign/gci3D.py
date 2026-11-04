#!/usr/bin/env python3
"""Grid convergence of the D = 0.10 m cases (10 / 7.07 / 5 mm cells, refinement ratio r = sqrt 2).

For each gas velocity, model level and quantity (outlet conversion, melt gas volume fraction, Sauter
diameter, interfacial area) the Richardson procedure of Roache (1994) as formalised by Celik et al. (2008):
  epsilon21 = f2 - f1 (fine - medium), epsilon32 = f3 - f2 (medium - coarse)
  observed order  p = ln|epsilon32/epsilon21| / ln r      (r = 1.4142 for all pairs)
  extrapolated    f_ext = f1 + epsilon21/(r^p - 1)
  fine-grid GCI   GCI21 = 1.25 |epsilon21/f1| / (r^p - 1)        (%)
  asymptotic check  GCI32/(r^p GCI21) ~ 1
Convergence is classified as monotone (p > 0, flag ok), oscillatory (epsilon21*epsilon32 < 0, flag osc)
or divergent (monotone but |epsilon21| >= |epsilon32|, i.e. p <= 0, flag div). Outside the asymptotic
range (osc, div) the observed order is meaningless and the GCI is evaluated conservatively with p = 1.
The batch-means standard error of X is printed so that discretisation and sampling errors can be compared.

usage: python3 gci3D.py [--summary manuscriptCES/data/c3D/c3D_summary.dat] [--out manuscriptCES/data/c3D/c3D_gci.dat]
"""
import argparse
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
R = math.sqrt(2.0)
LEVELS = ("lam", "BIT", "BITCB")
FLUXES = ("jg0p575", "jg11p5")
QUANT = (("X_pct", "X (%)"), ("alpha", "alpha_g (-)"), ("d32_mm", "d32 (mm)"), ("a", "a (1/m)"))


def read_summary(path):
    rows = {}
    lines = Path(path).read_text().split("\n")
    hdr = lines[0].split()
    for l in lines[1:]:
        if l.strip():
            v = l.split()
            rows[v[0]] = {k: (v[i] if k in ("case", "level") else float(v[i])) for i, k in enumerate(hdr)}
    return rows


def gci(f1, f2, f3):
    """f1 fine (5 mm), f2 medium (7.07 mm), f3 coarse (10 mm)."""
    e21, e32 = f2 - f1, f3 - f2
    out = dict(e21=e21, e32=e32, flag="ok", p=float("nan"), p_used=float("nan"), fext=float("nan"),
               gci21=float("nan"), gci32=float("nan"), asym=float("nan"))
    if e21 == 0:
        out.update(p=float("inf"), p_used=float("inf"), fext=f1, gci21=0.0, gci32=0.0, asym=1.0)
        return out
    if e21 * e32 < 0:
        out["flag"] = "osc"
    elif e32 != 0:
        out["p"] = math.log(abs(e32 / e21)) / math.log(R)
        if out["p"] <= 0:
            out["flag"] = "div"
    p_used = out["p"] if out["flag"] == "ok" else 1.0
    rp = R ** p_used - 1.0
    out.update(p_used=p_used, fext=f1 + e21 / rp,
               gci21=1.25 * abs(e21 / f1) / rp * 100 if f1 != 0 else float("nan"),
               gci32=1.25 * abs(e32 / f2) / rp * 100 if f2 != 0 else float("nan"))
    if out["gci21"] and not math.isnan(out["gci21"]) and out["gci21"] > 0:
        out["asym"] = out["gci32"] / (R ** p_used * out["gci21"])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--summary", default=str(HERE.parents[1] / "manuscriptCES/data/c3D/c3D_summary.dat"))
    ap.add_argument("--out", default=str(HERE.parents[1] / "manuscriptCES/data/c3D/c3D_gci.dat"))
    a = ap.parse_args()
    rows = read_summary(a.summary)
    lines = ["flux level quantity f10 f7p07 f5 e21 e32 p_obs p_used fext gci21_pct gci32_pct asym flag X_se5"]
    for fl in FLUXES:
        for lev in LEVELS:
            base = f"c3D_D100_{fl}_{lev}"
            names = (base + "_dx5", base + "_dx7p1", base)
            if not all(n in rows for n in names):
                print(f"{fl} {lev}: missing {[n for n in names if n not in rows]}")
                continue
            r1, r2, r3 = (rows[n] for n in names)
            print(f"\n=== j_g {fl}  {lev}   (10 / 7.07 / 5 mm)")
            print(f"{'quantity':12s} {'10mm':>9s} {'7.07mm':>9s} {'5mm':>9s} {'p':>6s} {'f_ext':>9s} {'GCI21%':>8s} {'GCI32%':>8s} {'asym':>6s}")
            for key, label in QUANT:
                g = gci(r1[key], r2[key], r3[key])
                flag = "" if g["flag"] == "ok" else " " + g["flag"] + " (p=1)"
                print(f"{label:12s} {r3[key]:9.4g} {r2[key]:9.4g} {r1[key]:9.4g} {g['p']:6.2f} {g['fext']:9.4g} {g['gci21']:8.2f} {g['gci32']:8.2f} {g['asym']:6.2f}{flag}")
                lines.append(f"{fl} {lev} {key} {r3[key]:.6g} {r2[key]:.6g} {r1[key]:.6g} {g['e21']:.4g} {g['e32']:.4g} {g['p']:.3f} {g['p_used']:.3f} "
                             f"{g['fext']:.6g} {g['gci21']:.3f} {g['gci32']:.3f} {g['asym']:.3f} {g['flag']} {r1.get('X_se', float('nan')):.3g}")
            print(f"{'X batch SE':12s} {r3['X_se']:9.2g} {r2['X_se']:9.2g} {r1['X_se']:9.2g}")
    Path(a.out).write_text("\n".join(lines) + "\n")
    print("\nwrote", a.out)


if __name__ == "__main__":
    main()
