#!/usr/bin/env python3
"""Write the manuscript data file of the one-dimensional Eulerian case (Fig. of1d, Section 4.1).

Reads postProcessing/axialProfiles/<time>/axis.xy of a 1D case (combined sample table with the header
"# y p p_rgh alpha.gas ... CH4.gas Ar.gas ... d.gas ... U.gas_y ...") and writes
    z X_pct alpha jg_mms a_1m p_kPa d32_mm  (every --stride cells, plus the last molten-metal cell)
with X from the argon balance of the gas mass fractions, jg = alpha_g U_g,y, a = 6 alpha_g/d_g.
Only cells below --zmax (default 1.135 m) in the molten metal are written: the last cell below the surface
and the headspace carry the composition of the gas-continuous region (homogeneous reaction over a long
residence time, mixing across the surface) and are not representative of the gas in the melt.

usage: python3 make_of1d_profiles.py CASE_DIR [--time 20] [--stride 8] [--zmax 1.135] [--out ../manuscriptCES/data/of1d_profiles.dat]
"""
import argparse
from pathlib import Path

M = {"CH4": 16.043e-3, "Ar": 39.948e-3}
RATIO_IN = (0.6164 / M["CH4"]) / (0.3836 / M["Ar"])   # molar CH4/Ar of the feed (80/20)


def read_axis(path):
    hdr, rows = None, []
    for line in Path(path).read_text().splitlines():
        if line.startswith("#"):
            toks = line[1:].split()
            if toks and toks[0] == "y":
                hdr = toks
            continue
        if line.strip():
            rows.append([float(v) for v in line.split()])
    return hdr, rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("case")
    ap.add_argument("--time", type=float, default=20.0)
    ap.add_argument("--stride", type=int, default=8)
    ap.add_argument("--zmax", type=float, default=1.135, help="exclude the cells touching the surface (default: below 1.135 m)")
    ap.add_argument("--out", default=str(Path(__file__).resolve().parents[1] / "manuscriptCES/data/of1d_profiles.dat"))
    a = ap.parse_args()
    root = Path(a.case) / "postProcessing/axialProfiles"
    tdir = min((d for d in root.iterdir() if d.name.replace(".", "", 1).isdigit()), key=lambda d: abs(float(d.name) - a.time))
    hdr, rows = read_axis(tdir / "axis.xy")
    c = {k: hdr.index(k) for k in ("y", "p", "alpha.gas", "alpha.metal", "CH4.gas", "Ar.gas", "d.gas", "U.gas_y")}
    melt = [r for r in rows if r[c["alpha.metal"]] >= 0.5 and r[c["y"]] <= a.zmax]
    sel = melt[::a.stride]
    if melt[-1] is not sel[-1]:
        sel.append(melt[-1])
    out = ["z X_pct alpha jg_mms a_1m p_kPa d32_mm"]
    for r in sel:
        X = 100 * (1 - (r[c["CH4.gas"]] / M["CH4"]) / (r[c["Ar.gas"]] / M["Ar"]) / RATIO_IN)
        al = r[c["alpha.gas"]]
        out.append(f"{r[c['y']]:.4f} {X:.3f} {al:.6f} {1000 * al * r[c['U.gas_y']]:.4f} {6 * al / r[c['d.gas']]:.4f} {r[c['p']] / 1000:.3f} {1000 * r[c['d.gas']]:.3f}")
    Path(a.out).write_text("\n".join(out) + "\n")
    print(f"time {tdir.name}: {len(sel)} rows written to {a.out}; top melt cell z = {melt[-1][c['y']]:.4f} m, "
          f"X = {float(out[-1].split()[1]):.2f} %, alpha = {melt[-1][c['alpha.gas']]:.4f}")
    # also print the conversion at the heights used in the text
    for z in (1.10, 1.13, 1.139):
        r = min(melt, key=lambda r: abs(r[c["y"]] - z))
        X = 100 * (1 - (r[c["CH4.gas"]] / M["CH4"]) / (r[c["Ar.gas"]] / M["Ar"]) / RATIO_IN)
        print(f"  z = {r[c['y']]:.4f}: X = {X:.2f} %, alpha = {r[c['alpha.gas']]:.4f}")


if __name__ == "__main__":
    main()
