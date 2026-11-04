#!/usr/bin/env python3
"""
Generate both Catalan comparison figures from one script:
1. Figure 3A (methane conversion vs reactor height)
2. Figure 3B (superficial gas velocity and pressure vs reactor height)
3. Figure 3C (alpha_g, d_vs, and reactive area density vs height)
"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, List, Tuple

import matplotlib.pyplot as plt

MW = {
    "CH4": 16.043,
    "Ar": 39.948,
}


def numeric_times(path: Path) -> List[float]:
    vals: List[float] = []
    for p in path.iterdir():
        if not p.is_dir():
            continue
        try:
            vals.append(float(p.name))
        except ValueError:
            continue
    return sorted(vals)


def nearest_time(path: Path, t_req: float | None) -> Tuple[float, Path]:
    vals = numeric_times(path)
    if not vals:
        raise FileNotFoundError(f"No time directories found in {path}")
    if t_req is None:
        t_sel = vals[-1]
    else:
        t_sel = min(vals, key=lambda x: abs(x - t_req))
    t_dir = path / f"{t_sel:g}"
    if not t_dir.is_dir():
        t_dir = min(
            (p for p in path.iterdir() if p.is_dir()),
            key=lambda p: abs(float(p.name) - t_sel),
        )
        t_sel = float(t_dir.name)
    return t_sel, t_dir


def find_combined_axis_file(time_dir: Path) -> Path:
    for c in (time_dir / "axis.xy", time_dir / "axis.raw"):
        if c.exists():
            return c
    for p in time_dir.glob("axis.*"):
        if p.is_file() and p.suffix in {".xy", ".raw"}:
            return p
    raise FileNotFoundError(f"Could not find axis sample file in {time_dir}")


def read_combined_axis_table(path: Path) -> Dict[str, List[float]]:
    header: List[str] | None = None
    cols: Dict[str, List[float]] = {}

    for line in path.read_text().splitlines():
        s = line.strip()
        if not s:
            continue
        if s.startswith("#"):
            hdr = s.lstrip("#").split()
            if hdr:
                header = hdr
                cols = {h: [] for h in header}
            continue
        if header is None:
            continue
        vals = [float(x) for x in s.split()]
        if len(vals) != len(header):
            continue
        for i, h in enumerate(header):
            cols[h].append(vals[i])

    if not cols:
        raise ValueError(f"No numeric table data found in {path}")
    return cols


def parse_series_file(path: Path) -> Dict[str, Tuple[List[float], List[float]]]:
    out: Dict[str, Tuple[List[float], List[float]]] = {}
    for line in path.read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        parts = s.split()
        if len(parts) < 3:
            continue
        key = parts[0]
        x = float(parts[1])
        y = float(parts[2])
        if key not in out:
            out[key] = ([], [])
        out[key][0].append(x)
        out[key][1].append(y)
    return out


def compute_openfoam_profiles(
    case_dir: Path,
    t_req: float | None,
) -> Tuple[float, List[float], List[float], List[float], List[float], List[float], List[float], List[float]]:
    sample_root = case_dir / "postProcessing" / "axialProfiles"
    t_sel, t_dir = nearest_time(sample_root, t_req)
    table = read_combined_axis_table(find_combined_axis_file(t_dir))

    needed = ["y", "CH4.gas", "Ar.gas", "alpha.gas", "d.gas", "p", "U.gas_y"]
    missing = [k for k in needed if k not in table]
    if missing:
        raise KeyError(f"Missing columns in sampled axis data: {', '.join(missing)}")

    y = table["y"]
    y_ch4 = table["CH4.gas"]
    y_ar = table["Ar.gas"]
    alpha_g = table["alpha.gas"]
    d_gas = table["d.gas"]
    p_kpa = [v / 1000.0 for v in table["p"]]
    u_gas_y = table["U.gas_y"]
    jg_mm_s = [1000.0 * alpha_g[i] * u_gas_y[i] for i in range(len(y))]

    n_ch4 = [max(v, 0.0) / MW["CH4"] for v in y_ch4]
    n_ar = [max(v, 0.0) / MW["Ar"] for v in y_ar]
    r_in = n_ch4[0] / max(n_ar[0], 1e-30)
    x_ch4_pct: List[float] = []
    for i in range(len(y)):
        ratio = n_ch4[i] / max(n_ar[i], 1e-30)
        x = 100.0 * (1.0 - ratio / max(r_in, 1e-30))
        x_ch4_pct.append(max(0.0, min(100.0, x)))

    a_reactive = [
        6.0 * max(alpha_g[i], 0.0) / max(d_gas[i], 1e-30)
        for i in range(len(y))
    ]
    return t_sel, y, x_ch4_pct, alpha_g, d_gas, a_reactive, p_kpa, jg_mm_s


def clip_openfoam_profiles(
    y: List[float],
    x_ch4_pct: List[float],
    alpha_g: List[float],
    d_gas: List[float],
    a_reactive: List[float],
    p_kpa: List[float],
    jg_mm_s: List[float],
    y_max: float,
) -> Tuple[List[float], List[float], List[float], List[float], List[float], List[float], List[float]]:
    keep = [i for i, yy in enumerate(y) if yy <= y_max + 1e-12]
    if len(keep) < 2:
        raise ValueError(
            f"No sufficient OpenFOAM points found with y <= {y_max}. "
            f"Available y range: {min(y):.6g} to {max(y):.6g}"
        )

    return (
        [y[i] for i in keep],
        [x_ch4_pct[i] for i in keep],
        [alpha_g[i] for i in keep],
        [d_gas[i] for i in keep],
        [a_reactive[i] for i in keep],
        [p_kpa[i] for i in keep],
        [jg_mm_s[i] for i in keep],
    )


def plot_fig3a(
    case_dir: Path,
    y: List[float],
    x_ch4_pct: List[float],
    ref_file: Path,
) -> Path:
    refs = parse_series_file(ref_file)

    plt.style.use("default")
    fig, ax = plt.subplots(figsize=(10.5, 6.6))

    if "catalan1065" in refs:
        xx, yy = refs["catalan1065"]
        ax.plot(xx, yy, color="black", lw=2.0, ls=(0, (7, 6)), label="Catalan predicted 1065C (cat)")
    if "catalan1040" in refs:
        xx, yy = refs["catalan1040"]
        ax.plot(xx, yy, color="#d11f1f", lw=2.0, ls="-", label="Catalan predicted 1040C (cat)")
    if "catalan1040_noncat" in refs:
        xx, yy = refs["catalan1040_noncat"]
        ax.plot(xx, yy, color="#2a63c7", lw=1.8, ls=(0, (4, 6)), label="Catalan predicted 1040C (non-cat)")
    if "upham_exp1065" in refs:
        xx, yy = refs["upham_exp1065"]
        ax.plot(
            xx,
            yy,
            ls="none",
            marker="^",
            ms=6.0,
            mec="#4a4a4a",
            mfc="white",
            mew=1.0,
            label="Upham exp 1065C",
        )
    if "upham_exp1040" in refs:
        xx, yy = refs["upham_exp1040"]
        ax.plot(
            xx,
            yy,
            ls="none",
            marker="o",
            ms=5.5,
            mec="#d11f1f",
            mfc="#d11f1f",
            mew=0.6,
            label="Upham exp 1040C",
        )

    ax.plot(y, x_ch4_pct, color="#8a00ff", lw=2.4, label="OpenFOAM 1D (1040 C)")

    ax.set_xlim(0.0, max(1.2, float(max(y)) if y else 1.2))
    ax.set_ylim(0.0, 100.0)
    ax.set_xlabel("Reactor height (m)")
    ax.set_ylabel("CH4 conversion X_CH4 (%)")
    ax.grid(True, alpha=0.22)
    ax.legend(loc="upper left", frameon=False, fontsize=10)
    fig.tight_layout()

    out = case_dir / "catalan_fig3A_comparison.png"
    fig.savefig(out, dpi=220)
    plt.close(fig)
    return out


def plot_fig3c(
    case_dir: Path,
    y: List[float],
    alpha_g: List[float],
    d_gas: List[float],
    a_reactive: List[float],
    ref_file: Path,
) -> Path:
    refs = parse_series_file(ref_file)

    fig, axs = plt.subplots(3, 1, figsize=(10.5, 9.2), sharex=True)

    axs[0].plot(y, alpha_g, color="#1f9e77", lw=2.3, label="OpenFOAM")
    if "alpha_ref" in refs:
        xr, yr = refs["alpha_ref"]
        axs[0].plot(xr, yr, "o", ms=5.8, color="#d8a104", label="Catalan ref")
    axs[0].set_ylabel(r"$\alpha_g$ (-)")
    axs[0].grid(True, alpha=0.22)
    axs[0].legend(loc="upper left", frameon=False, fontsize=9)

    axs[1].plot(y, d_gas, color="#2a63c7", lw=2.3, label="OpenFOAM")
    if "dvs_ref" in refs:
        xr, yr = refs["dvs_ref"]
        axs[1].plot(xr, yr, "o", ms=5.8, color="#d8a104", label="Catalan ref")
    axs[1].set_ylabel(r"$d_{vs}$ (m)")
    axs[1].grid(True, alpha=0.22)
    axs[1].legend(loc="upper left", frameon=False, fontsize=9)

    axs[2].plot(y, a_reactive, color="#b85a00", lw=2.3, label="OpenFOAM")
    if "aReactive_ref" in refs:
        xr, yr = refs["aReactive_ref"]
        axs[2].plot(xr, yr, "o", ms=5.8, color="#d8a104", label="Catalan ref")
    axs[2].set_ylabel(r"$a_{reactive}=6\alpha_g/d_{vs}$ (1/m)")
    axs[2].set_xlabel("Reactor height (m)")
    axs[2].grid(True, alpha=0.22)
    axs[2].legend(loc="upper left", frameon=False, fontsize=9)

    x_max = max(1.2, float(max(y)) if y else 1.2)
    axs[2].set_xlim(0.0, x_max)
    fig.tight_layout()

    out = case_dir / "catalan_fig3C_comparison.png"
    fig.savefig(out, dpi=220)
    plt.close(fig)
    return out


def plot_fig3b(
    case_dir: Path,
    y: List[float],
    jg_mm_s: List[float],
    p_kpa: List[float],
    ref_file: Path,
) -> Tuple[Path, Path]:
    refs = parse_series_file(ref_file)

    plt.style.use("default")
    fig_jg, ax_jg = plt.subplots(figsize=(10.5, 6.6))
    fig_p, ax_p = plt.subplots(figsize=(10.5, 6.6))

    if "jg_ref" in refs:
        xr, yr = refs["jg_ref"]
        ax_jg.plot(
            xr,
            yr,
            color="black",
            lw=2.0,
            ls=(0, (7, 6)),
            label="Catalan-Rezaei Fig. 3B ref",
        )
    if "p_ref_kPa" in refs:
        xr, yr = refs["p_ref_kPa"]
        ax_p.plot(
            xr,
            yr,
            color="#d11f1f",
            lw=2.0,
            ls=(0, (7, 6)),
            label="Catalan-Rezaei Fig. 3B ref",
        )

    ax_jg.plot(y, jg_mm_s, color="#1f9e77", lw=2.4, label="OpenFOAM")
    ax_p.plot(y, p_kpa, color="#b85a00", lw=2.4, label="OpenFOAM")

    x_max = max(1.2, float(max(y)) if y else 1.2)

    ax_jg.set_xlim(0.0, x_max)
    ax_jg.set_xlabel("Reactor height (m)")
    ax_jg.set_ylabel(r"Superficial gas velocity $j_g$ (mm/s)")
    ax_jg.grid(True, alpha=0.22)
    ax_jg.legend(loc="upper left", frameon=False, fontsize=10)
    fig_jg.tight_layout()
    out_jg = case_dir / "catalan_fig3B_jg_comparison.png"
    fig_jg.savefig(out_jg, dpi=220)
    plt.close(fig_jg)

    ax_p.set_xlim(0.0, x_max)
    ax_p.set_xlabel("Reactor height (m)")
    ax_p.set_ylabel("Pressure (kPa)")
    ax_p.grid(True, alpha=0.22)
    ax_p.legend(loc="upper right", frameon=False, fontsize=10)
    fig_p.tight_layout()
    out_p = case_dir / "catalan_fig3B_pressure_comparison.png"
    fig_p.savefig(out_p, dpi=220)
    plt.close(fig_p)

    return out_jg, out_p


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Generate Catalan comparisons (Fig. 3A, 3B and 3C) from one command."
    )
    parser.add_argument(
        "--case-dir",
        type=Path,
        default=Path(__file__).resolve().parent,
        help="Case directory (default: script directory)",
    )
    parser.add_argument(
        "--time",
        type=float,
        default=None,
        help="Requested output time (nearest available in axialProfiles is used)",
    )
    parser.add_argument(
        "--reference3a",
        type=Path,
        default=None,
        help=(
            "Optional Fig. 3A reference file override. "
            "Default: CatalanRezaeiData/catalan_fig3A_reference.dat"
        ),
    )
    parser.add_argument(
        "--reference3c",
        type=Path,
        default=None,
        help=(
            "Optional Fig. 3C reference file override. "
            "Default: CatalanRezaeiData/catalan_fig3C_reference.dat"
        ),
    )
    parser.add_argument(
        "--reference3b",
        type=Path,
        default=None,
        help=(
            "Optional Fig. 3B reference file override. "
            "Default: CatalanRezaeiData/catalan_fig3B_reference.dat"
        ),
    )
    parser.add_argument(
        "--skip-3a",
        action="store_true",
        help="Skip Figure 3A comparison",
    )
    parser.add_argument(
        "--skip-3b",
        action="store_true",
        help="Skip Figure 3B comparison",
    )
    parser.add_argument(
        "--skip-3c",
        action="store_true",
        help="Skip Figure 3C comparison",
    )
    parser.add_argument(
        "--openfoam-max-y",
        type=float,
        default=1.12,
        help=(
            "Maximum reactor height (m) used for OpenFOAM curves only. "
            "Reference curves remain full-height. Default: 1.12"
        ),
    )
    args = parser.parse_args()

    case_dir = args.case_dir.resolve()
    data_dir = case_dir / "CatalanRezaeiData"
    ref3a = args.reference3a.resolve() if args.reference3a is not None else data_dir / "catalan_fig3A_reference.dat"
    ref3b = args.reference3b.resolve() if args.reference3b is not None else data_dir / "catalan_fig3B_reference.dat"
    ref3c = args.reference3c.resolve() if args.reference3c is not None else data_dir / "catalan_fig3C_reference.dat"

    if args.skip_3a and args.skip_3b and args.skip_3c:
        raise SystemExit("All figure flags are skipped; nothing to do.")

    t_sel, y, x_ch4_pct, alpha_g, d_gas, a_reactive, p_kpa, jg_mm_s = compute_openfoam_profiles(case_dir, args.time)
    y, x_ch4_pct, alpha_g, d_gas, a_reactive, p_kpa, jg_mm_s = clip_openfoam_profiles(
        y=y,
        x_ch4_pct=x_ch4_pct,
        alpha_g=alpha_g,
        d_gas=d_gas,
        a_reactive=a_reactive,
        p_kpa=p_kpa,
        jg_mm_s=jg_mm_s,
        y_max=args.openfoam_max_y,
    )

    print(f"Case: {case_dir}")
    print(f"Time: {t_sel:g} s")
    print(f"OpenFOAM plot range: y <= {args.openfoam_max_y:g} m")
    print("Done.")

    if not args.skip_3a:
        fig3a = plot_fig3a(case_dir, y, x_ch4_pct, ref3a)
        print(f"  Figure 3A PNG: {fig3a}")
    if not args.skip_3b:
        fig3b_jg, fig3b_p = plot_fig3b(case_dir, y, jg_mm_s, p_kpa, ref3b)
        print(f"  Figure 3B j_g PNG: {fig3b_jg}")
        print(f"  Figure 3B p PNG  : {fig3b_p}")
    if not args.skip_3c:
        fig3c = plot_fig3c(case_dir, y, alpha_g, d_gas, a_reactive, ref3c)
        print(f"  Figure 3C PNG: {fig3c}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
