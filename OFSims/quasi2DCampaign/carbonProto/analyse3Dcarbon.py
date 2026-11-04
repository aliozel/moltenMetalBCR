#!/usr/bin/env python3
"""Carbon population balance on the 3D D300 high-flux flow (carbon3D runs restarted at 80 s): reads the fetched
postProcessing of carbonProto/results3D/<case>/ and writes pgfplots tables to manuscriptCES/data/carbon/
(c3D_<variant>_psd_melt.dat, c3D_<variant>_psd_top.dat, c3D_<variant>_melt_ts.dat, c3D_carbon_stats.dat) and prints
the numbers for section 4.6 (volume-median diameter, alpha-weighted mean, fraction above 100 um, melt solid fraction).

usage: python3 analyse3Dcarbon.py [case ...]   (default: all cases in results3D/)
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RES = HERE / "results3D"
OUT = HERE.parents[2] / "manuscriptCES" / "data" / "carbon"
T0 = 80.0


def read_dist(case, region):
    out = {}
    base = case / "postProcessing" / f"carbonSize{region}"
    if not base.exists():
        return out
    for d in base.iterdir():
        f = d / f"carbonSize{region}.xy"
        t = round(float(d.name), 3)
        if f.exists() and t not in out:
            a = np.loadtxt(f, comments="#")
            if a.ndim == 2 and a.shape[0] > 1:
                out[t] = (a[:, 0], a[:, 1])
    return dict(sorted(out.items()))


def read_series(case, name):
    rows = []
    base = case / "postProcessing" / name
    if not base.exists():
        return np.zeros((0, 2))
    for d in sorted(base.iterdir(), key=lambda p: float(p.name)):
        f = d / "volFieldValue.dat"
        if f.exists():
            a = np.loadtxt(f, comments="#")
            rows.append(np.atleast_2d(a))
    if not rows:
        return np.zeros((0, 2))
    a = np.vstack(rows)
    _, i = np.unique(a[:, 0], return_index=True)
    return a[i]


def stats(d, V):
    V = np.clip(V, 0, None)
    c = np.cumsum(V) / V.sum()
    d50 = np.exp(np.interp(0.5, c, np.log(d)))
    dmean = (V * d).sum() / V.sum()          # volume-weighted mean diameter
    return d50, dmean, V[d > 1e-4].sum() / V.sum(), V[d > 1e-5].sum() / V.sum(), V[-1] / V.sum()


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    cases = [RES / c for c in sys.argv[1:]] if len(sys.argv) > 1 else sorted(p for p in RES.iterdir() if p.is_dir())
    summary = []
    for case in cases:
        tag = case.name.replace("c3Dc_D300_jg11p5_", "")
        melt, top = read_dist(case, "Melt"), read_dist(case, "Top")
        if not melt:
            print(f"{case.name}: no distributions yet")
            continue
        times = sorted(melt)
        sel = [t for t in times if abs(t - round(t)) < 1e-3 and t > T0]
        print(f"== {case.name}: {len(times)} distribution times, t = {times[0]:g} .. {times[-1]:g} s")
        print(f"{'t-80 (s)':>8} {'d50 um':>8} {'dmean um':>9} {'>10um':>7} {'>100um':>7} {'topGroup':>8} | top: {'d50 um':>8} {'>100um':>7} {'topGroup':>8}")
        rows = []
        for t in times:
            m = stats(*melt[t])
            tp = stats(*top[t]) if t in top else (np.nan,) * 5
            rows.append((t - T0, m[0] * 1e6, m[1] * 1e6, m[3], m[2], m[4], tp[0] * 1e6, tp[2], tp[4]))
            if t in sel or t == times[-1]:
                print(f"{t - T0:8.2f} {m[0] * 1e6:8.2f} {m[1] * 1e6:9.2f} {m[3]:7.3f} {m[2]:7.3f} {m[4]:8.3f} | "
                      f"{tp[0] * 1e6:8.2f} {tp[2]:7.3f} {tp[4]:8.3f}")
        np.savetxt(OUT / f"c3D_{tag}_psd_stats.dat", rows, fmt="%.5g",
                   header="t_s d50melt_um dmeanmelt_um melt_gt10um melt_gt100um melt_topgroup d50top_um top_gt100um top_topgroup",
                   comments="")
        d = melt[times[-1]][0]
        tsel = sel if sel else [times[-1]]
        for region, dist in (("melt", melt), ("top", top)):
            use = [t for t in tsel if t in dist]
            if not use:
                continue
            cols = [d * 1e6] + [dist[t][1] for t in use]
            np.savetxt(OUT / f"c3D_{tag}_psd_{region}.dat", np.column_stack(cols), fmt="%.5g",
                       header="d_um " + " ".join(f"t{int(round(t - T0))}" for t in use), comments="")
        a, ad = read_series(case, "carbonMelt"), read_series(case, "carbonMeltSize")
        n = min(len(a), len(ad))
        if n:
            ts = np.column_stack([a[:n, 0] - T0, a[:n, 1], ad[:n, 1] * 1e6])
            np.savetxt(OUT / f"c3D_{tag}_melt_ts.dat", ts, fmt="%.5g", header="t_s alpha_s dmean_um", comments="")
            print(f"   melt alpha_s {ts[0, 1]:.3g} -> {ts[-1, 1]:.3g}; alpha-weighted mean d {ts[0, 2]:.2f} -> {ts[-1, 2]:.2f} um")
        m = stats(*melt[times[-1]])
        summary.append((tag, times[-1] - T0, m[0] * 1e6, m[1] * 1e6, m[3], m[2], m[4], ts[-1, 1] if n else np.nan))
    with open(OUT / "c3D_carbon_stats.dat", "w") as o:
        o.write("case t_s d50_um dmean_um gt10um gt100um topgroup alpha_s\n")
        for r in summary:
            o.write(r[0] + " " + " ".join(f"{v:.5g}" for v in r[1:]) + "\n")


if __name__ == "__main__":
    main()
