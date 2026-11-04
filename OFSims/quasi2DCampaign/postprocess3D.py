#!/usr/bin/env python3
"""Post-process the 3D BCR cases (generate3D.py) into pgfplots tables (header row, no comments).

Per case (results3D/<case>/postProcessing):
  outlet conversion   argon balance on the area-integrated instantaneous molar fluxes through
                      y = 1.10 m (plane110), time-averaged over t >= tavg; uncertainty from batch
                      means (nb batches): standard error of the batch means
  melt averages       alpha_g, a = <6 alpha/d>, k (meltAverage), gas-weighted d (meltGasWeighted),
                      each with batch-means standard errors; d32 = 6 <alpha>/<a>
  max melt speeds     maxMag of U.gas / U.metal / U.solid below y = 1.10 m (meltMaxSpeed), max over t >= tavg
  axial profiles      layerAverage of the time-averaged fields over t >= tavg (window_table): alpha, d32 = 6<alpha>/<aInt>,
                      a, flux-based X = 1 - (<N_CH4>/<N_Ar>)/ratio_in, k, rms metal velocity
  radial profiles     radialProfiles at y = 0.25/0.50/0.75/1.00 m: alpha, U_metal,y, k
  bubble sizes        time-averaged normalised volume distribution in the melt

Writes OUT/c3D_summary.dat, OUT/c3D_jg*_<level>.dat (versus D), OUT/<case>_{axial,radial,bsd}.dat.

Statistics window: [tavg, end of run] by default. WINDOWS (or --window PATTERN=T1:T2) sets a per-case window
[T1, T2]; T2 must be a write time of the profile function objects (every 4 s from 40 s).
"""
import argparse
import fnmatch
import math
import re
from pathlib import Path

M = {"CH4": 16.043e-3, "Ar": 39.948e-3}
Y_EVAL = 1.10   # evaluation plane, below the free surface
RATIO_IN = (0.6164 / M["CH4"]) / (0.3836 / M["Ar"])

# Per-case statistics windows (fnmatch pattern on the case name -> (t1, t2)). The low-flux D100 cases sit in an
# unstable axisymmetric steady plume until 60-100 s and only then meander; they ran to 150 s (last profile
# write 148 s) and are averaged after the break-up. All other cases use [tavg, end].
WINDOWS = {"c3D_D100_jg0p575_*": (100.0, 148.0)}


def read_table(path):
    hdr, rows = None, []
    for line in Path(path).read_text().splitlines():
        if line.startswith("#"):
            toks = line[1:].split()
            if toks and toks[0] in ("x", "y", "z", "Time", "d"):
                hdr = toks
            continue
        if line.strip():
            try:
                rows.append([float(v) for v in line.split()])
            except ValueError:
                pass
    return hdr, rows


def time_dirs(d, tmin=-1e30):
    out = []
    for p in Path(d).iterdir():
        try:
            t = float(p.name)
        except ValueError:
            continue
        if t >= tmin - 1e-9:
            out.append((t, p))
    return sorted(out)


def window_table(fo_dir, fname_glob, tavg, t1=None, t2=None):
    """Profile table of the time-averaged fields over [t1, t2] (default [tavg, last write]).

    The fieldAverage means start at t0 = tavg and run continuously over restarts, so the window mean follows
    exactly from the running means written at t1 and t2: ((t2 - t0) M(t2) - (t1 - t0) M(t1)) / (t2 - t1).
    Cases generated before 2026-10-23 used the keyword timeStart, which OF13 ignores, so their means run
    from t0 = 0; detected by outputs written before tavg."""
    dirs = time_dirs(fo_dir)

    def at(t):
        tt, d = min(dirs, key=lambda td: abs(td[0] - t))
        assert abs(tt - t) < 1e-6, f"no write at t = {t} in {fo_dir}"
        return read_table(next(d.glob(fname_glob)))

    t0 = 0.0 if any(t < tavg - 1e-6 for t, _ in dirs) else tavg
    t1 = tavg if t1 is None else t1
    t2 = dirs[-1][0] if t2 is None else t2
    h, rows2 = at(t2)
    if abs(t1 - t0) < 1e-6:
        return h, rows2
    _, rows1 = at(t1)
    out = []
    for r1, r2 in zip(rows1, rows2):
        out.append([r2[0]] + [((t2 - t0) * b - (t1 - t0) * a) / (t2 - t1) for a, b in zip(r1[1:], r2[1:])])
    return h, out


def series(pp, fo, fname, t1, t2=math.inf):
    """Concatenate a function-object time series over restarts; keep t1 <= t <= t2."""
    hdr, rows = None, []
    for t, d in time_dirs(pp / fo):
        f = d / fname
        if f.exists():
            h, r = read_table(f)
            hdr = h or hdr
            rows += r
    rows = sorted({r[0]: r for r in rows if t1 <= r[0] <= t2 + 1e-9}.values())
    return hdr, rows


def batch_stats(vals, nb):
    n = len(vals)
    mean = sum(vals) / n
    if n < 2 * nb:
        return mean, float("nan")
    size = n // nb
    bm = [sum(vals[i * size:(i + 1) * size]) / size for i in range(nb)]
    mb = sum(bm) / nb
    var = sum((b - mb) ** 2 for b in bm) / (nb - 1)
    return mean, math.sqrt(var / nb)


def interp1(xq, xs, ys):
    """Piecewise-linear interpolation of (xs, ys) at the points xq; xs ascending, repeated values allowed."""
    import bisect
    out = []
    for x in xq:
        if x <= xs[0]:
            out.append(ys[0])
        elif x >= xs[-1]:
            out.append(ys[-1])
        else:
            j = bisect.bisect_right(xs, x)
            x0, x1 = xs[j - 1], xs[j]
            out.append(ys[j - 1] if x1 == x0 else ys[j - 1] + (ys[j] - ys[j - 1]) * (x - x0) / (x1 - x0))
    return out


def col_index(hdr, key):
    for i, h in enumerate(hdr):
        if key in h:
            return i
    raise KeyError(key)


def phase_velocity_cols(hdr):
    """Columns of <alpha_l>, <alpha_g U_g>_y and <alpha_l U_l>_y, or None for cases without these means.

    OpenFOAM truncates the column names to 16 characters (alphaUMean.ga...), so the vector components are located
    from alphaMean.metal, which the function objects write directly before alphaUMean.gas and alphaUMean.metal.
    """
    if "alphaMean.metal" not in hdr:
        return None
    i = hdr.index("alphaMean.metal")
    assert hdr[i + 1].startswith("alphaUMean.ga") and hdr[i + 4].startswith("alphaUMean.me"), hdr[i:i + 7]
    return i, i + 2, i + 5


def parse_name(name):
    m = re.match(r"c3D_D(\d+)_jg([0-9p]+)_(\w+)", name)
    if m:
        return int(m.group(1)) / 1000, float(m.group(2).replace("p", ".")) / 1000, m.group(3)
    m = re.match(r"c3D_upham_T(\d+)_(\w+)", name)
    return 0.03, 5.75e-4, m.group(2) + "_T" + m.group(1)


def process(case, out, tavg, nb, win=None):
    """win = (t1, t2) statistics window, or None for [tavg, end of run]."""
    pp = case / "postProcessing"
    D, jg, level = parse_name(case.name)
    res = {"case": case.name, "D_mm": D * 1000, "jg_mms": jg * 1000, "level": level}
    t1, t2 = win if win else (tavg, math.inf)

    hdr, rows = series(pp, "plane110", "surfaceFieldValue.dat", t1, t2)
    ic, ia = col_index(hdr, "NCH4"), col_index(hdr, "NAr")
    # conversion per batch from the ratio of batch-averaged fluxes
    n = len(rows)
    size = max(1, n // nb)
    Xb = []
    for i in range(nb):
        blk = rows[i * size:(i + 1) * size]
        if blk:
            nc = sum(r[ic] for r in blk)
            na = sum(r[ia] for r in blk)
            Xb.append(100 * (1 - (nc / na) / RATIO_IN))
    nc, na = sum(r[ic] for r in rows), sum(r[ia] for r in rows)
    res["X_pct"] = 100 * (1 - (nc / na) / RATIO_IN)
    mb = sum(Xb) / len(Xb)
    res["X_se"] = math.sqrt(sum((x - mb) ** 2 for x in Xb) / (len(Xb) - 1) / len(Xb)) if len(Xb) > 1 else float("nan")
    res["t_start"] = rows[0][0] if rows else float("nan")
    res["t_end"] = rows[-1][0] if rows else float("nan")

    hdr, rows = series(pp, "meltAverage", "volFieldValue.dat", t1, t2)
    for key, name in (("alpha.gas", "alpha"), ("aInt", "a"), ("k.metal", "k")):
        try:
            i = col_index(hdr, key)
            res[name], res[name + "_se"] = batch_stats([r[i] for r in rows], nb)
        except KeyError:
            res[name], res[name + "_se"] = 0.0, 0.0
    res["d32_mm"] = 1000 * 6 * res["alpha"] / res["a"] if res["a"] > 0 else float("nan")
    hdr, rows = series(pp, "meltGasWeighted", "volFieldValue.dat", t1, t2)
    i = col_index(hdr, "d.gas")
    res["dgw_mm"], res["dgw_se"] = [1000 * v for v in batch_stats([r[i] for r in rows], nb)]
    hdr, rows = series(pp, "meltMaxSpeed", "volFieldValue.dat", t1, t2)
    for key, name in (("U.gas", "umax_g"), ("U.metal", "umax_l")):
        i = col_index(hdr, key)
        res[name] = max(r[i] for r in rows) if rows else float("nan")

    # axial profiles (layer averages of the fields time-averaged over the window)
    wt1, wt2 = (win[0], win[1]) if win else (None, None)
    h, rows = window_table(pp / "layerProfiles", "*.xy", tavg, wt1, wt2)
    y = [r[0] for r in rows]
    al = [r[col_index(h, "alphaMean.gas")] for r in rows]
    ai = [r[col_index(h, "aIntMean")] for r in rows]
    Nc = [r[col_index(h, "NCH4Mean")] for r in rows]
    Na = [r[col_index(h, "NArMean")] for r in rows]
    kk = [r[col_index(h, "kMean.metal")] for r in rows] if any("kMean" in x for x in h) else [0] * len(rows)
    # phase-weighted vertical velocities <alpha_k U_k,y>/<alpha_k> (cross-section and time averages)
    pv = phase_velocity_cols(h)
    nan = float("nan")
    ug = [r[pv[1]] / r[col_index(h, "alphaMean.gas")] if pv and r[col_index(h, "alphaMean.gas")] > 1e-9 else nan
          for r in rows]
    ul = [r[pv[2]] / r[pv[0]] if pv and r[pv[0]] > 1e-9 else nan for r in rows]
    # bulk melt values from the layer profiles below the evaluation plane (y <= 1.10 m): with a resolved free
    # surface the melt box of the function objects (up to 1.15 m) contains the gas-continuous surface layer
    sel = [j for j in range(len(y)) if y[j] <= Y_EVAL]
    if sel:
        res["alpha"] = sum(al[j] for j in sel) / len(sel)
        res["a"] = sum(ai[j] for j in sel) / len(sel)
        res["k"] = sum(kk[j] for j in sel) / len(sel)
        res["d32_mm"] = 1000 * 6 * res["alpha"] / res["a"] if res["a"] > 0 else float("nan")
        res["alpha_se"] = res["a_se"] = res["k_se"] = float("nan")   # time series of the box are not usable
    with open(out / f"{case.name}_axial.dat", "w") as o:
        o.write("y alpha d32_mm a_1m X_pct k_m2s2 ug_mms ul_mms\n")
        for j in range(len(y)):
            if y[j] > 1.10:   # evaluation plane; the layer at the degassing boundary is not flux-conservative
                break
            d32 = 6000 * al[j] / ai[j] if ai[j] > 0 else float("nan")
            X = 100 * (1 - (Nc[j] / Na[j]) / RATIO_IN) if Na[j] > 0 else float("nan")
            o.write(f"{y[j]:.4f} {al[j]:.6g} {d32:.5g} {ai[j]:.5g} {X:.5g} {kk[j]:.5g} {1000 * ug[j]:.5g} {1000 * ul[j]:.5g}\n")

    # radial profiles
    last = time_dirs(pp / "radialProfiles")[-1][1]
    cols = {}
    for f in sorted(last.glob("y*.xy")):
        h, rows = window_table(pp / "radialProfiles", f.name, tavg, wt1, wt2)
        pv = phase_velocity_cols(h)
        ia = col_index(h, "alphaMean.gas")
        if pv:   # phase-weighted <alpha_k U_k,y>/<alpha_k>; the gas velocity is undefined where the gas is absent
            Ul = [r[pv[2]] / r[pv[0]] if r[pv[0]] > 1e-9 else float("nan") for r in rows]
            Ug = [r[pv[1]] / r[ia] if r[ia] > 1e-6 else float("nan") for r in rows]
        else:    # older runs: plain time mean of the metal velocity (alpha_l close to 1 in the melt)
            Ul = [r[col_index(h, "UMean.metal_y")] for r in rows]
            Ug = [float("nan")] * len(rows)
        cols[f.stem] = ([r[0] for r in rows], [r[ia] for r in rows], Ul, Ug)
    keys = sorted(cols)
    # the sample lines at different heights may differ by a point where a line crosses a cell face
    xg = sorted(set(cols[keys[0]][0]))
    prof = {k: tuple(interp1(xg, cols[k][0], cols[k][m]) for m in (1, 2, 3)) for k in keys}
    with open(out / f"{case.name}_radial.dat", "w") as o:
        o.write("x_m " + " ".join(f"alpha_{k} Uly_{k}_mms Ugy_{k}_mms" for k in keys) + "\n")
        for i, x in enumerate(xg):
            o.write(f"{x:.5g} " + " ".join(
                f"{prof[k][0][i]:.6g} {1000 * prof[k][1][i]:.6g} {1000 * prof[k][2][i]:.6g}" for k in keys) + "\n")

    # bubble size distribution
    acc, nbsd, dd = None, 0, None
    for t, d in time_dirs(pp / "bubbleSizeDistribution", t1):
        if t > t2 + 1e-6:
            break
        fs = list(d.glob("*.xy"))
        if fs:
            h, rows = read_table(fs[0])
            dd = [r[0] for r in rows]
            v = [r[1] for r in rows]
            acc = v if acc is None else [p + q for p, q in zip(acc, v)]
            nbsd += 1
    if acc:
        with open(out / f"{case.name}_bsd.dat", "w") as o:
            o.write("d_mm V\n")
            for a, b in zip(dd, acc):
                o.write(f"{1000 * a:.5g} {b / nbsd:.6g}\n")
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cases", nargs="*")
    ap.add_argument("--tavg", type=float, default=40.0)
    ap.add_argument("--batches", type=int, default=5)
    ap.add_argument("--out", default=str(Path(__file__).resolve().parents[2] / "manuscriptCES/data/c3D"))
    ap.add_argument("--window", action="append", default=[], metavar="PATTERN=T1:T2",
                    help="statistics window for the cases matching PATTERN (adds to or overrides WINDOWS)")
    ap.add_argument("--no-windows", action="store_true", help="ignore WINDOWS: use [tavg, end] for every case")
    a = ap.parse_args()
    windows = {} if a.no_windows else dict(WINDOWS)
    for w in a.window:
        pat, span = w.split("=")
        windows[pat] = tuple(float(v) for v in span.split(":"))
    here = Path(__file__).resolve().parent
    cases = [Path(c) for c in a.cases] or sorted((here / "results3D").glob("c3D_*"))
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    keys = ["case", "D_mm", "jg_mms", "level", "X_pct", "X_se", "alpha", "alpha_se", "a", "a_se", "d32_mm",
            "dgw_mm", "dgw_se", "k", "k_se", "umax_g", "umax_l", "t_start", "t_end"]
    rows = []
    for c in cases:
        win = next((w for pat, w in windows.items() if fnmatch.fnmatch(c.name, pat)), None)
        try:
            rows.append(process(c, out, a.tavg, a.batches, win))
            print("ok  ", c.name)
        except Exception as e:
            print("skip", c.name, type(e).__name__, e)
    with open(out / "c3D_summary.dat", "w") as o:
        o.write(" ".join(keys) + "\n")
        for r in rows:
            o.write(" ".join(r[k] if isinstance(r[k], str) else f"{r[k]:.6g}" for k in keys) + "\n")
    groups = {}
    for r in rows:
        if r["case"].startswith("c3D_D") and r["case"].count("_") == 3:
            groups.setdefault((r["jg_mms"], r["level"]), []).append(r)
    for (jg, lev), rs in groups.items():
        tag = f"jg{jg:g}".replace(".", "p")
        with open(out / f"c3D_{tag}_{lev}.dat", "w") as o:
            o.write("D_m X_pct X_se alpha_pct a_1m d32_mm k_m2s2\n")
            for r in sorted(rs, key=lambda r: r["D_mm"]):
                o.write(f"{r['D_mm'] / 1000:.3f} {r['X_pct']:.4g} {r['X_se']:.3g} {100 * r['alpha']:.4g} "
                        f"{r['a']:.4g} {r['d32_mm']:.4g} {r['k']:.4g}\n")
    print((out / "c3D_summary.dat").read_text())


if __name__ == "__main__":
    main()
