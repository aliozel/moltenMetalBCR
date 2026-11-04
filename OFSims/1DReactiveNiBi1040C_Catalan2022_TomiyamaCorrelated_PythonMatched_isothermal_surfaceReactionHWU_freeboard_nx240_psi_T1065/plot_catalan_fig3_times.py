#!/usr/bin/env python3
"""
Plot Catalan Fig. 3 comparisons at selected times and as a time average.

This wrapper reuses compare_catalan_fig3.py for the OpenFOAM profile
extraction and reference-data parsing.  It produces:

1. One set of overlay figures with all requested times together.
2. One set of time-averaged figures using every available axialProfiles
   timestep from the requested averaging start time onward.

Individual figures for each requested time can still be generated with
--include-individual.
"""

from __future__ import annotations

import argparse
import os
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

_cache_root = Path(tempfile.gettempdir())
os.environ.setdefault("MPLCONFIGDIR", str(_cache_root / "matplotlib-cache-bcr"))
os.environ.setdefault("XDG_CACHE_HOME", str(_cache_root / "xdg-cache-bcr"))

import matplotlib.pyplot as plt

from compare_catalan_fig3 import (
    clip_openfoam_profiles,
    compute_openfoam_profiles,
    numeric_times,
    parse_series_file,
    plot_fig3a,
    plot_fig3b,
    plot_fig3c,
)


#DEFAULT_TIMES = [10.0, 20.0, 50.0, 100.0, 150.0, 200.0, 250.0, 300.0, 350.0, 400.0, 450.0, 500.0]
#DEFAULT_TIMES = [10.0, 20.0, 40.0, 60.0, 80.0, 100.0]
DEFAULT_TIMES = [2.0, 4.0, 8.0, 12.0, 16.0, 20.0]
DEFAULT_AVERAGE_START_TIME = 10.0

@dataclass(frozen=True)
class Profile:
    requested_time: float
    selected_time: float
    y: list[float]
    x_ch4_pct: list[float]
    alpha_g: list[float]
    d_gas: list[float]
    a_reactive: list[float]
    p_kpa: list[float]
    jg_mm_s: list[float]
    label: str


def time_label(value: float) -> str:
    return f"t{value:g}s".replace(".", "p")


def average_label(value: float) -> str:
    return f"from{value:g}s".replace(".", "p")


def move_with_time_suffix(path: Path, selected_time: float) -> Path:
    target = path.with_name(f"{time_label(selected_time)}_{path.name}")
    path.replace(target)
    return target


def resolve_output_dir(case_dir: Path, output_dir: Path) -> Path:
    if output_dir.is_absolute():
        return output_dir
    return case_dir / output_dir


def parse_times(values: Iterable[str]) -> list[float]:
    times = [float(v) for v in values]
    if not times:
        raise argparse.ArgumentTypeError("At least one time is required.")
    return times


def compute_clipped_profile(
    case_dir: Path,
    requested_time: float,
    openfoam_max_y: float,
    label: str | None = None,
) -> Profile:
    (
        selected_time,
        y,
        x_ch4_pct,
        alpha_g,
        d_gas,
        a_reactive,
        p_kpa,
        jg_mm_s,
    ) = compute_openfoam_profiles(case_dir, requested_time)

    y, x_ch4_pct, alpha_g, d_gas, a_reactive, p_kpa, jg_mm_s = clip_openfoam_profiles(
        y=y,
        x_ch4_pct=x_ch4_pct,
        alpha_g=alpha_g,
        d_gas=d_gas,
        a_reactive=a_reactive,
        p_kpa=p_kpa,
        jg_mm_s=jg_mm_s,
        y_max=openfoam_max_y,
    )

    return Profile(
        requested_time=requested_time,
        selected_time=selected_time,
        y=y,
        x_ch4_pct=x_ch4_pct,
        alpha_g=alpha_g,
        d_gas=d_gas,
        a_reactive=a_reactive,
        p_kpa=p_kpa,
        jg_mm_s=jg_mm_s,
        label=label or f"OpenFOAM {selected_time:g} s",
    )


def interpolate_values(x_src: list[float], v_src: list[float], x_dst: list[float]) -> list[float]:
    if len(x_src) == len(x_dst) and all(abs(a - b) <= 1e-12 for a, b in zip(x_src, x_dst)):
        return list(v_src)

    if len(x_src) < 2:
        raise ValueError("Need at least two points to interpolate profile data.")

    out: list[float] = []
    j = 0
    for x in x_dst:
        if x <= x_src[0]:
            out.append(v_src[0])
            continue
        if x >= x_src[-1]:
            out.append(v_src[-1])
            continue
        while j < len(x_src) - 2 and x_src[j + 1] < x:
            j += 1
        x0 = x_src[j]
        x1 = x_src[j + 1]
        v0 = v_src[j]
        v1 = v_src[j + 1]
        w = (x - x0) / max(x1 - x0, 1e-30)
        out.append((1.0 - w) * v0 + w * v1)
    return out


def average_series(profiles: list[Profile], attr: str, y_base: list[float]) -> list[float]:
    values = [interpolate_values(profile.y, getattr(profile, attr), y_base) for profile in profiles]
    return [sum(row) / len(row) for row in zip(*values)]


def average_profiles(profiles: list[Profile], start_time: float) -> Profile:
    if not profiles:
        raise ValueError("No profiles are available for averaging.")

    y_base = profiles[0].y
    t_min = min(profile.selected_time for profile in profiles)
    t_max = max(profile.selected_time for profile in profiles)
    label = f"OpenFOAM time average {t_min:g}-{t_max:g} s ({len(profiles)} samples)"

    return Profile(
        requested_time=start_time,
        selected_time=t_max,
        y=y_base,
        x_ch4_pct=average_series(profiles, "x_ch4_pct", y_base),
        alpha_g=average_series(profiles, "alpha_g", y_base),
        d_gas=average_series(profiles, "d_gas", y_base),
        a_reactive=average_series(profiles, "a_reactive", y_base),
        p_kpa=average_series(profiles, "p_kpa", y_base),
        jg_mm_s=average_series(profiles, "jg_mm_s", y_base),
        label=label,
    )


def available_average_profiles(case_dir: Path, start_time: float, openfoam_max_y: float) -> list[Profile]:
    sample_root = case_dir / "postProcessing" / "axialProfiles"
    times = [t for t in numeric_times(sample_root) if t >= start_time - 1e-12]
    if not times:
        raise FileNotFoundError(f"No axialProfiles time directories found for t >= {start_time:g} s.")
    return [compute_clipped_profile(case_dir, t, openfoam_max_y) for t in times]


def profile_colors(profiles: list[Profile]) -> list[tuple[float, float, float, float] | str]:
    if len(profiles) == 1:
        return ["#8a00ff"]
    return [plt.cm.viridis(i / (len(profiles) - 1)) for i in range(len(profiles))]


def max_profile_y(profiles: list[Profile]) -> float:
    return max(1.2, max(max(profile.y) for profile in profiles))


def plot_profile_set_fig3a(output_dir: Path, filename: str, profiles: list[Profile], ref_file: Path) -> Path:
    refs = parse_series_file(ref_file)

    fig, ax = plt.subplots(figsize=(10.5, 6.6))

    if "catalan1065" in refs:
        xx, yy = refs["catalan1065"]
        ax.plot(xx, yy, color="0.25", lw=1.6, ls=(0, (7, 6)), label="Catalan predicted 1065C (cat)")
    if "catalan1040" in refs:
        xx, yy = refs["catalan1040"]
        ax.plot(xx, yy, color="0.1", lw=1.8, ls="-", label="Catalan predicted 1040C (cat)")
    if "catalan1040_noncat" in refs:
        xx, yy = refs["catalan1040_noncat"]
        ax.plot(xx, yy, color="0.45", lw=1.4, ls=(0, (4, 6)), label="Catalan predicted 1040C (non-cat)")
    if "upham_exp1040" in refs:
        xx, yy = refs["upham_exp1040"]
        ax.plot(xx, yy, ls="none", marker="o", ms=5.0, mec="0.2", mfc="white", mew=0.9, label="Upham exp 1040C")

    for color, profile in zip(profile_colors(profiles), profiles):
        ax.plot(profile.y, profile.x_ch4_pct, color=color, lw=2.3, label=profile.label)

    ax.set_xlim(0.0, max_profile_y(profiles))
    ax.set_ylim(0.0, 100.0)
    ax.set_xlabel("Reactor height (m)")
    ax.set_ylabel("CH4 conversion X_CH4 (%)")
    ax.grid(True, alpha=0.22)
    ax.legend(loc="upper left", frameon=False, fontsize=9)
    fig.tight_layout()

    out = output_dir / filename
    fig.savefig(out, dpi=220)
    plt.close(fig)
    return out


def plot_profile_set_fig3b(output_dir: Path, prefix: str, profiles: list[Profile], ref_file: Path) -> tuple[Path, Path]:
    refs = parse_series_file(ref_file)
    colors = profile_colors(profiles)

    fig_jg, ax_jg = plt.subplots(figsize=(10.5, 6.6))
    fig_p, ax_p = plt.subplots(figsize=(10.5, 6.6))

    if "jg_ref" in refs:
        xr, yr = refs["jg_ref"]
        ax_jg.plot(xr, yr, color="0.15", lw=1.8, ls=(0, (7, 6)), label="Catalan-Rezaei Fig. 3B ref")
    if "p_ref_kPa" in refs:
        xr, yr = refs["p_ref_kPa"]
        ax_p.plot(xr, yr, color="0.15", lw=1.8, ls=(0, (7, 6)), label="Catalan-Rezaei Fig. 3B ref")

    for color, profile in zip(colors, profiles):
        ax_jg.plot(profile.y, profile.jg_mm_s, color=color, lw=2.3, label=profile.label)
        ax_p.plot(profile.y, profile.p_kpa, color=color, lw=2.3, label=profile.label)

    x_max = max_profile_y(profiles)

    ax_jg.set_xlim(0.0, x_max)
    ax_jg.set_xlabel("Reactor height (m)")
    ax_jg.set_ylabel(r"Superficial gas velocity $j_g$ (mm/s)")
    ax_jg.grid(True, alpha=0.22)
    ax_jg.legend(loc="upper left", frameon=False, fontsize=9)
    fig_jg.tight_layout()
    out_jg = output_dir / f"{prefix}_catalan_fig3B_jg_comparison.png"
    fig_jg.savefig(out_jg, dpi=220)
    plt.close(fig_jg)

    ax_p.set_xlim(0.0, x_max)
    ax_p.set_xlabel("Reactor height (m)")
    ax_p.set_ylabel("Pressure (kPa)")
    ax_p.grid(True, alpha=0.22)
    ax_p.legend(loc="upper right", frameon=False, fontsize=9)
    fig_p.tight_layout()
    out_p = output_dir / f"{prefix}_catalan_fig3B_pressure_comparison.png"
    fig_p.savefig(out_p, dpi=220)
    plt.close(fig_p)

    return out_jg, out_p


def plot_profile_set_fig3c(output_dir: Path, filename: str, profiles: list[Profile], ref_file: Path) -> Path:
    refs = parse_series_file(ref_file)
    colors = profile_colors(profiles)

    fig, axs = plt.subplots(3, 1, figsize=(10.5, 9.2), sharex=True)

    if "alpha_ref" in refs:
        xr, yr = refs["alpha_ref"]
        axs[0].plot(xr, yr, "o", ms=5.0, color="0.25", label="Catalan ref")
    if "dvs_ref" in refs:
        xr, yr = refs["dvs_ref"]
        axs[1].plot(xr, yr, "o", ms=5.0, color="0.25", label="Catalan ref")
    if "aReactive_ref" in refs:
        xr, yr = refs["aReactive_ref"]
        axs[2].plot(xr, yr, "o", ms=5.0, color="0.25", label="Catalan ref")

    for color, profile in zip(colors, profiles):
        axs[0].plot(profile.y, profile.alpha_g, color=color, lw=2.1, label=profile.label)
        axs[1].plot(profile.y, profile.d_gas, color=color, lw=2.1, label=profile.label)
        axs[2].plot(profile.y, profile.a_reactive, color=color, lw=2.1, label=profile.label)

    axs[0].set_ylabel(r"$\alpha_g$ (-)")
    axs[1].set_ylabel(r"$d_{vs}$ (m)")
    axs[2].set_ylabel(r"$a_{reactive}=6\alpha_g/d_{vs}$ (1/m)")
    axs[2].set_xlabel("Reactor height (m)")
    axs[2].set_xlim(0.0, max_profile_y(profiles))

    for ax in axs:
        ax.grid(True, alpha=0.22)
        ax.legend(loc="upper left", frameon=False, fontsize=8)

    fig.tight_layout()
    out = output_dir / filename
    fig.savefig(out, dpi=220)
    plt.close(fig)
    return out


def plot_one_time(
    profile: Profile,
    output_dir: Path,
    ref3a: Path,
    ref3b: Path,
    ref3c: Path,
    skip_3a: bool,
    skip_3b: bool,
    skip_3c: bool,
) -> list[Path]:
    outputs: list[Path] = []

    if not skip_3a:
        outputs.append(
            move_with_time_suffix(
                plot_fig3a(output_dir, profile.y, profile.x_ch4_pct, ref3a),
                profile.selected_time,
            )
        )
    if not skip_3b:
        fig3b_jg, fig3b_p = plot_fig3b(output_dir, profile.y, profile.jg_mm_s, profile.p_kpa, ref3b)
        outputs.append(move_with_time_suffix(fig3b_jg, profile.selected_time))
        outputs.append(move_with_time_suffix(fig3b_p, profile.selected_time))
    if not skip_3c:
        outputs.append(
            move_with_time_suffix(
                plot_fig3c(output_dir, profile.y, profile.alpha_g, profile.d_gas, profile.a_reactive, ref3c),
                profile.selected_time,
            )
        )

    print(f"Requested {profile.requested_time:g} s -> sampled {profile.selected_time:g} s")
    for out in outputs:
        print(f"  {out}")
    return outputs


def plot_all_times(
    output_dir: Path,
    profiles: list[Profile],
    ref3a: Path,
    ref3b: Path,
    ref3c: Path,
    skip_3a: bool,
    skip_3b: bool,
    skip_3c: bool,
) -> list[Path]:
    outputs: list[Path] = []

    if not skip_3a:
        outputs.append(plot_profile_set_fig3a(output_dir, "all_times_catalan_fig3A_comparison.png", profiles, ref3a))
    if not skip_3b:
        fig3b_jg, fig3b_p = plot_profile_set_fig3b(output_dir, "all_times", profiles, ref3b)
        outputs.extend([fig3b_jg, fig3b_p])
    if not skip_3c:
        outputs.append(plot_profile_set_fig3c(output_dir, "all_times_catalan_fig3C_comparison.png", profiles, ref3c))

    print("Combined all-times plots:")
    for out in outputs:
        print(f"  {out}")
    return outputs


def plot_time_average(
    case_dir: Path,
    output_dir: Path,
    start_time: float,
    openfoam_max_y: float,
    ref3a: Path,
    ref3b: Path,
    ref3c: Path,
    skip_3a: bool,
    skip_3b: bool,
    skip_3c: bool,
) -> list[Path]:
    source_profiles = available_average_profiles(case_dir, start_time, openfoam_max_y)
    averaged = average_profiles(source_profiles, start_time)
    prefix = f"average_{average_label(start_time)}"
    outputs: list[Path] = []

    if not skip_3a:
        outputs.append(plot_profile_set_fig3a(output_dir, f"{prefix}_catalan_fig3A_comparison.png", [averaged], ref3a))
    if not skip_3b:
        fig3b_jg, fig3b_p = plot_profile_set_fig3b(output_dir, prefix, [averaged], ref3b)
        outputs.extend([fig3b_jg, fig3b_p])
    if not skip_3c:
        outputs.append(plot_profile_set_fig3c(output_dir, f"{prefix}_catalan_fig3C_comparison.png", [averaged], ref3c))

    print(
        f"Time-average plots: t >= {start_time:g} s, "
        f"{len(source_profiles)} sampled profiles, "
        f"{source_profiles[0].selected_time:g}-{source_profiles[-1].selected_time:g} s"
    )
    for out in outputs:
        print(f"  {out}")
    return outputs


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Generate Catalan Fig. 3 comparison PNGs for selected and averaged OpenFOAM output times."
    )
    parser.add_argument(
        "--case-dir",
        type=Path,
        default=Path(__file__).resolve().parent,
        help="Case directory. Default: this script's directory.",
    )
    parser.add_argument(
        "--times",
        nargs="+",
        default=[f"{t:g}" for t in DEFAULT_TIMES],
        help="Requested output times in seconds. Default: 10 20 30 40 50.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("catalan_fig3_time_series"),
        help="Directory for PNGs. Relative paths are under the case directory.",
    )
    parser.add_argument(
        "--openfoam-max-y",
        type=float,
        default=1.13,
        help="Maximum reactor height (m) used for OpenFOAM curves. Default: 1.12.",
    )
    parser.add_argument(
        "--average-start-time",
        type=float,
        default=DEFAULT_AVERAGE_START_TIME,
        help="Use every available timestep at or after this time for the averaged plots. Default: 20.",
    )
    parser.add_argument("--skip-3a", action="store_true", help="Skip Figure 3A conversion plot.")
    parser.add_argument("--skip-3b", action="store_true", help="Skip Figure 3B velocity/pressure plots.")
    parser.add_argument("--skip-3c", action="store_true", help="Skip Figure 3C holdup/diameter/area plot.")
    parser.add_argument(
        "--include-individual",
        action="store_true",
        help="Also generate separate plots for each requested time.",
    )
    parser.add_argument(
        "--skip-combined",
        action="store_true",
        help="Skip overlay plots that show all requested times on the same axes.",
    )
    parser.add_argument(
        "--skip-average",
        action="store_true",
        help="Skip time-averaged plots.",
    )
    args = parser.parse_args()

    if args.skip_3a and args.skip_3b and args.skip_3c:
        raise SystemExit("All figure groups are skipped; nothing to do.")

    case_dir = args.case_dir.resolve()
    data_dir = case_dir / "CatalanRezaeiData"
    output_dir = resolve_output_dir(case_dir, args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    ref3a = data_dir / "catalan_fig3A_reference.dat"
    ref3b = data_dir / "catalan_fig3B_reference.dat"
    ref3c = data_dir / "catalan_fig3C_reference.dat"

    requested_times = parse_times(args.times)

    print(f"Case: {case_dir}")
    print(f"Output directory: {output_dir}")
    print(f"OpenFOAM plot range: y <= {args.openfoam_max_y:g} m")

    total_outputs = 0
    profiles: list[Profile] = []

    for requested_time in requested_times:
        profile = compute_clipped_profile(case_dir, requested_time, args.openfoam_max_y)
        profiles.append(profile)
        print(f"Requested {profile.requested_time:g} s -> sampled {profile.selected_time:g} s")

    if args.include_individual:
        for profile in profiles:
            total_outputs += len(
                plot_one_time(
                    profile=profile,
                    output_dir=output_dir,
                    ref3a=ref3a,
                    ref3b=ref3b,
                    ref3c=ref3c,
                    skip_3a=args.skip_3a,
                    skip_3b=args.skip_3b,
                    skip_3c=args.skip_3c,
                )
            )

    if not args.skip_combined:
        total_outputs += len(
            plot_all_times(
                output_dir=output_dir,
                profiles=profiles,
                ref3a=ref3a,
                ref3b=ref3b,
                ref3c=ref3c,
                skip_3a=args.skip_3a,
                skip_3b=args.skip_3b,
                skip_3c=args.skip_3c,
            )
        )

    if not args.skip_average:
        total_outputs += len(
            plot_time_average(
                case_dir=case_dir,
                output_dir=output_dir,
                start_time=args.average_start_time,
                openfoam_max_y=args.openfoam_max_y,
                ref3a=ref3a,
                ref3b=ref3b,
                ref3c=ref3c,
                skip_3a=args.skip_3a,
                skip_3b=args.skip_3b,
                skip_3c=args.skip_3c,
            )
        )

    print(f"Generated {total_outputs} PNG files.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
