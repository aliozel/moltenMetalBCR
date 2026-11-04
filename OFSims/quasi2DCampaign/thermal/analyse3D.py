#!/usr/bin/env python3
"""Frozen-flow thermal results of the 3D campaign (thermal/runs3D/<case>/meltEnergy.dat + meltEnergyProfiles.dat,
fetched from Rocks) -> manuscriptCES/data/c3D/thermal_summary.dat, per-case axial/radial profile tables, and the
numbers quoted in section 4.5.

Conduction reference for a uniformly heated cylinder with the wall at T_w: centre deficit q''' R^2/(4 kappa), volume
mean deficit q''' R^2/(8 kappa). The effective conductivity is defined from the computed mean deficit,
kappa_eff = q''' R^2/(8 |theta_mean|), and D_eff = kappa_eff/(rho c_p).
"""
import math
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
RUNS = HERE / "runs3D"
DATA = HERE.parents[2] / "manuscriptCES" / "data" / "c3D"
KAPPA, RHOCP, H = 20.0, 1.78e6, 1.15
sys.path.insert(0, str(HERE.parent))
from postprocess3D import parse_name  # noqa: E402


def read_dat(p):
    d, walls = {}, {}
    for line in p.read_text().splitlines():
        t = line.split()
        if not t:
            continue
        if t[0].startswith("wall_"):
            walls[t[0][5:-2]] = dict(Q=float(t[1]), area=float(t[3]), q=float(t[5]), qmax=float(t[7]))
        else:
            d[t[0]] = float(t[1])
    return d, walls


def read_profiles(p):
    sec, out = None, {"axial": [], "radial": [], "wall": []}
    for line in p.read_text().splitlines():
        if line.startswith("#"):
            sec = "axial" if "axial" in line else "radial" if "radial" in line else "wall"
            continue
        if sec and line.strip():
            out[sec].append([float(v) for v in line.split()])
    return out


def main():
    rows = []
    for run in sorted(RUNS.iterdir()):
        dat = run / "meltEnergy.dat"
        if not dat.exists():
            continue
        d, walls = read_dat(dat)
        D, jg, level = parse_name(run.name)
        R = D / 2
        Q = -d["reactionHeat_W"]
        Vm = d["meltVolume_m3"]
        q3 = Q / Vm
        thm, thmin = d["thetaMeltMean_K"], d["thetaMin_K"]
        dT_cond_mean = q3 * R * R / (8 * KAPPA)
        kappa_eff = q3 * R * R / (8 * max(-thm, 1e-12))
        side = [w for n, w in walls.items() if n not in ("bottomWall",) and not n.startswith("inlet")]
        bottom = walls.get("bottomWall")
        qs = sum(w["Q"] for w in side) / max(sum(w["area"] for w in side), 1e-12)
        qsmax = max(w["qmax"] for w in side) if side else 0
        qb = bottom["q"] if bottom else 0
        fs = sum(w["Q"] for w in side) / max(d["wallHeatIn_W"], 1e-12)
        rows.append(dict(case=run.name, D_mm=1000 * D, jg_mms=1000 * jg, level=level, Q_W=Q, q_cross_kWm2=Q / (math.pi * R * R) / 1000,
                         q_side_Wm2=qs, q_side_max_Wm2=qsmax, q_bottom_Wm2=qb, side_fraction=fs, theta_mean_K=thm, theta_min_K=thmin,
                         theta_rate_K=d["thetaRateWeighted_K"], rate_change_pct=100 * d["relativeRateChange"],
                         dT_cond_centre_K=q3 * R * R / (4 * KAPPA), dT_cond_mean_K=dT_cond_mean,
                         kappa_eff_ratio=kappa_eff / KAPPA, D_eff_m2s=kappa_eff / RHOCP, surface_fraction=d["surfaceFraction"],
                         balance_pct=100 * (d["wallHeatIn_W"] - Q) / Q))
        prof = run / "meltEnergyProfiles.dat"
        if prof.exists():
            pr = read_profiles(prof)
            with open(DATA / f"thermal_{run.name}_axial.dat", "w") as o:
                o.write("y theta_mean_K theta_min_K melt_m3 Q_W\n")
                for r in pr["axial"]:
                    if r[3] > 0:
                        o.write(" ".join(f"{v:.6g}" for v in r) + "\n")
            with open(DATA / f"thermal_{run.name}_radial.dat", "w") as o:
                o.write("rR theta_K\n")
                for r in pr["radial"]:
                    o.write(f"{r[0]:.3f} {r[1]:.6g}\n")
            with open(DATA / f"thermal_{run.name}_wall.dat", "w") as o:
                o.write("y q_Wm2 area_m2\n")
                for r in pr["wall"]:
                    if r[2] > 0:
                        o.write(" ".join(f"{v:.6g}" for v in r) + "\n")
    keys = list(rows[0].keys())
    with open(DATA / "thermal_summary.dat", "w") as o:
        o.write(" ".join(keys) + "\n")
        for r in rows:
            o.write(" ".join(f"{r[k]:.6g}" if isinstance(r[k], float) else str(r[k]) for k in keys) + "\n")
    print(f"{'case':30s} {'Q W':>8s} {'q_cross':>8s} {'q_side':>7s} {'q_bot':>7s} {'sideFr':>6s} {'th_mean':>8s} {'th_min':>8s} "
          f"{'dTcond':>7s} {'rate%':>7s} {'keff/k':>7s} {'Deff':>8s} {'bal%':>5s}")
    for r in rows:
        print(f"{r['case']:30s} {r['Q_W']:8.1f} {r['q_cross_kWm2']:8.2f} {r['q_side_Wm2']:7.1f} {r['q_bottom_Wm2']:7.1f} {r['side_fraction']:6.2f} "
              f"{r['theta_mean_K']:8.3f} {r['theta_min_K']:8.3f} {r['dT_cond_centre_K']:7.2f} {r['rate_change_pct']:7.3f} "
              f"{r['kappa_eff_ratio']:7.1f} {r['D_eff_m2s']:8.1e} {r['balance_pct']:5.1f}")


if __name__ == "__main__":
    main()
