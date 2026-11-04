#!/usr/bin/env python3
"""
Reduced 1D diagnostic model for the Catalan-Rezaei 1040 C BCR cases.

This is not a replacement for OpenFOAM multiphaseEuler.  It is a fast axial
reactor audit model that uses the same case-scale quantities and the same
kinetic/drag correlations where practical:

* Gas species plug-flow balances for CH4, H2, and Ar.
* Ideal-gas concentrations.
* Isothermal operation by default.
* Optional catalytic surface reaction.
* TomiyamaCorrelated, Ishii-Zuber, Schiller-Naumann, or imposed-alpha holdup.

The model is written in flux form per reactor cross-sectional area.  Molar
fluxes are kmol/(m2 s), concentrations are kmol/m3, and z is the upward axial
coordinate in m.
"""

from __future__ import annotations

import argparse
import csv
import math
import os
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Callable


R_UNIVERSAL = 8.314462618  # J/(mol K)
G = 9.81


MW = {
    "CH4": 16.043,  # kg/kmol, numerically equal to g/mol
    "H2": 2.016,
    "Ar": 39.948,
}


SPECIES_MU = {
    "CH4": 1.1e-5,
    "H2": 8.9e-6,
    "Ar": 2.3e-5,
}


@dataclass(frozen=True)
class Geometry:
    diameter: float
    height: float

    @property
    def area(self) -> float:
        return math.pi * self.diameter**2 / 4.0


@dataclass(frozen=True)
class Liquid:
    rho: float
    mu: float
    sigma: float

    @property
    def nu(self) -> float:
        return self.mu / self.rho


@dataclass(frozen=True)
class Kinetics:
    bulk_af: float = 2.5663016494257664e10
    bulk_betaf: float = 0.0
    bulk_taf: float = 34271.3670247147
    bulk_ar: float = 3676.597613980878
    bulk_betar: float = 1.0
    bulk_tar: float = 23301.97499198489
    bulk_ch4_order: float = 1.0809
    surface_a: float = 78812.73023565777
    surface_beta: float = 0.0
    surface_ta: float = 25016.649848887017

    def bulk_rate(self, c_ch4: float, c_h2: float, temperature: float) -> float:
        """Return CH4 decomposition rate in kmol/(m3_gas s)."""
        c_ch4 = max(c_ch4, 0.0)
        c_h2 = max(c_h2, 0.0)
        kf = self.bulk_af * temperature**self.bulk_betaf * math.exp(-self.bulk_taf / temperature)
        kr = self.bulk_ar * temperature**self.bulk_betar * math.exp(-self.bulk_tar / temperature)
        forward = kf * c_ch4**self.bulk_ch4_order
        reverse = kr * c_h2**2
        return forward - reverse

    def surface_velocity(self, temperature: float) -> float:
        """Return catalytic surface velocity in m/s."""
        return self.surface_a * temperature**self.surface_beta * math.exp(-self.surface_ta / temperature)


@dataclass(frozen=True)
class State:
    j_ch4: float
    j_h2: float
    j_ar: float

    @property
    def total(self) -> float:
        return max(self.j_ch4 + self.j_h2 + self.j_ar, 1e-300)


@dataclass(frozen=True)
class LocalFields:
    z: float
    pressure: float
    c_total: float
    x_ch4: float
    x_h2: float
    x_ar: float
    c_ch4: float
    c_h2: float
    c_ar: float
    superficial_velocity: float
    alpha_g: float
    slip_velocity: float
    interfacial_area: float
    r_bulk: float
    r_surface: float
    conversion: float


def mole_fractions_from_mass_fractions(y_ch4: float, y_ar: float, y_h2: float = 0.0) -> dict[str, float]:
    n_ch4 = y_ch4 / MW["CH4"]
    n_ar = y_ar / MW["Ar"]
    n_h2 = y_h2 / MW["H2"] if y_h2 else 0.0
    total = n_ch4 + n_ar + n_h2
    if total <= 0:
        raise ValueError("Inlet mass fractions must define a nonzero gas mixture.")
    return {"CH4": n_ch4 / total, "Ar": n_ar / total, "H2": n_h2 / total}


def gas_density(pressure: float, temperature: float, x: dict[str, float]) -> float:
    mw_mix = sum(xi * MW[name] for name, xi in x.items())  # kg/kmol
    return pressure * mw_mix / (1000.0 * R_UNIVERSAL * temperature)


def gas_viscosity(x: dict[str, float]) -> float:
    return sum(xi * SPECIES_MU[name] for name, xi in x.items())


def cdre_schiller_naumann(reynolds: float) -> float:
    reynolds = max(reynolds, 1e-30)
    if reynolds < 1000.0:
        return 24.0 * (1.0 + 0.15 * reynolds**0.687)
    return 0.44 * reynolds


def cdre_tomiyama_correlated(reynolds: float, eotvos: float, a_coeff: float = 24.0) -> float:
    return max(
        a_coeff * min(1.0 + 0.15 * max(reynolds, 0.0) ** 0.687, 3.0),
        8.0 * eotvos * reynolds / (3.0 * eotvos + 12.0),
    )


def cdre_ishii_zuber(
    reynolds: float,
    eotvos: float,
    alpha_d: float,
    mu_d: float,
    mu_c: float,
) -> float:
    alpha_limited = min(max(alpha_d, 0.0), 0.999)
    mu_star = (mu_d + 0.4 * mu_c) / (mu_d + mu_c)
    mu_mix = mu_c * max(1.0 - alpha_limited, 1e-3) ** (-2.5 * mu_star)
    re_m = reynolds * mu_c / mu_mix
    cdre_sphere = (
        24.0 * (1.0 + 0.1 * max(re_m, 0.0) ** 0.75)
        if re_m <= 1000.0
        else 0.44 * re_m
    )
    f_corr = max((mu_c / mu_mix) * math.sqrt(max(1.0 - alpha_limited, 0.0)), 1e-3)
    e_alpha = (1.0 + 17.67 * f_corr**0.8571428) / (18.67 * f_corr)
    cdre_ellipse = e_alpha * 0.6666 * math.sqrt(max(eotvos, 0.0)) * reynolds
    if cdre_ellipse >= cdre_sphere:
        return min(cdre_ellipse, reynolds * (1.0 - alpha_limited) ** 2 * 2.66667)
    return cdre_sphere


def terminal_slip_velocity(
    drag_model: str,
    j_g: float,
    diameter: float,
    liquid: Liquid,
    rho_g: float,
    mu_g: float,
    imposed_alpha: float,
    tomiyama_a: float,
) -> tuple[float, float]:
    """Return gas holdup alpha_g and slip/phase velocity from drag balance."""
    if drag_model == "imposed-alpha":
        alpha = min(max(imposed_alpha, 1e-8), 0.95)
        return alpha, j_g / alpha

    delta_rho = max(liquid.rho - rho_g, 1e-12)
    eotvos = G * delta_rho * diameter**2 / liquid.sigma

    def cdre_for_u(u: float, alpha_guess: float) -> float:
        reynolds = max(u * diameter / liquid.nu, 1e-30)
        if drag_model == "tomiyama":
            return cdre_tomiyama_correlated(reynolds, eotvos, tomiyama_a)
        if drag_model == "ishii-zuber":
            return cdre_ishii_zuber(reynolds, eotvos, alpha_guess, mu_g, liquid.mu)
        if drag_model == "schiller-naumann":
            return cdre_schiller_naumann(reynolds)
        raise ValueError(f"Unknown drag model: {drag_model}")

    # Solve Ki(u, alpha)*u = delta_rho*g, with alpha = j/u.
    lo = max(j_g / 0.95, 1e-8)
    hi = max(0.01, lo * 2.0)

    def residual(u: float) -> float:
        alpha = min(max(j_g / max(u, 1e-30), 1e-8), 0.95)
        cdre = cdre_for_u(u, alpha)
        ki = 0.75 * cdre * liquid.rho * liquid.nu / diameter**2
        return ki * u - delta_rho * G

    while residual(hi) < 0.0 and hi < 100.0:
        hi *= 2.0

    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if residual(mid) > 0.0:
            hi = mid
        else:
            lo = mid

    u_slip = 0.5 * (lo + hi)
    alpha = min(max(j_g / max(u_slip, 1e-30), 1e-8), 0.95)
    return alpha, u_slip


def hydrostatic_pressure(z: float, geometry: Geometry, p_top: float, liquid: Liquid) -> float:
    return p_top + liquid.rho * G * max(geometry.height - z, 0.0)


def local_fields(
    z: float,
    state: State,
    inlet_ch4_flux: float,
    geometry: Geometry,
    liquid: Liquid,
    kinetics: Kinetics,
    args: argparse.Namespace,
) -> LocalFields:
    if args.pressure_mode == "constant":
        pressure = args.pressure
    elif args.pressure_mode == "linear":
        pressure = args.pressure_bottom + (args.pressure_top - args.pressure_bottom) * z / geometry.height
    else:
        pressure = hydrostatic_pressure(z, geometry, args.pressure_top, liquid)

    c_total = pressure / (R_UNIVERSAL * args.temperature) / 1000.0
    x_ch4 = max(state.j_ch4, 0.0) / state.total
    x_h2 = max(state.j_h2, 0.0) / state.total
    x_ar = max(state.j_ar, 0.0) / state.total
    c_ch4 = x_ch4 * c_total
    c_h2 = x_h2 * c_total
    c_ar = x_ar * c_total
    j_superficial = state.total / c_total

    x = {"CH4": x_ch4, "H2": x_h2, "Ar": x_ar}
    rho_g = gas_density(pressure, args.temperature, x)
    mu_g = gas_viscosity(x)
    alpha_g, slip = terminal_slip_velocity(
        args.drag_model,
        j_superficial,
        args.bubble_diameter,
        liquid,
        rho_g,
        mu_g,
        args.imposed_alpha,
        args.tomiyama_a,
    )
    interfacial_area = 6.0 * alpha_g / args.bubble_diameter

    r_bulk = kinetics.bulk_rate(c_ch4, c_h2, args.temperature)
    if args.surface_reaction == "on":
        r_surface = interfacial_area * kinetics.surface_velocity(args.temperature) * c_ch4
    else:
        r_surface = 0.0

    conversion = 1.0 - max(state.j_ch4, 0.0) / max(inlet_ch4_flux, 1e-300)
    return LocalFields(
        z=z,
        pressure=pressure,
        c_total=c_total,
        x_ch4=x_ch4,
        x_h2=x_h2,
        x_ar=x_ar,
        c_ch4=c_ch4,
        c_h2=c_h2,
        c_ar=c_ar,
        superficial_velocity=j_superficial,
        alpha_g=alpha_g,
        slip_velocity=slip,
        interfacial_area=interfacial_area,
        r_bulk=r_bulk,
        r_surface=r_surface,
        conversion=conversion,
    )


def rhs(
    z: float,
    state: State,
    inlet_ch4_flux: float,
    geometry: Geometry,
    liquid: Liquid,
    kinetics: Kinetics,
    args: argparse.Namespace,
) -> State:
    fields = local_fields(z, state, inlet_ch4_flux, geometry, liquid, kinetics, args)
    reaction_per_reactor_volume = fields.alpha_g * fields.r_bulk + fields.r_surface
    return State(
        j_ch4=-reaction_per_reactor_volume,
        j_h2=2.0 * reaction_per_reactor_volume,
        j_ar=0.0,
    )


def add_state(a: State, b: State, scale: float) -> State:
    return State(a.j_ch4 + scale * b.j_ch4, a.j_h2 + scale * b.j_h2, a.j_ar + scale * b.j_ar)


def clamp_state(state: State) -> State:
    return State(max(state.j_ch4, 0.0), max(state.j_h2, 0.0), max(state.j_ar, 0.0))


def rk4_step(
    z: float,
    state: State,
    dz: float,
    inlet_ch4_flux: float,
    geometry: Geometry,
    liquid: Liquid,
    kinetics: Kinetics,
    args: argparse.Namespace,
) -> State:
    f: Callable[[float, State], State] = lambda zz, ss: rhs(
        zz, ss, inlet_ch4_flux, geometry, liquid, kinetics, args
    )
    k1 = f(z, state)
    k2 = f(z + 0.5 * dz, clamp_state(add_state(state, k1, 0.5 * dz)))
    k3 = f(z + 0.5 * dz, clamp_state(add_state(state, k2, 0.5 * dz)))
    k4 = f(z + dz, clamp_state(add_state(state, k3, dz)))
    return clamp_state(
        State(
            state.j_ch4 + dz * (k1.j_ch4 + 2.0 * k2.j_ch4 + 2.0 * k3.j_ch4 + k4.j_ch4) / 6.0,
            state.j_h2 + dz * (k1.j_h2 + 2.0 * k2.j_h2 + 2.0 * k3.j_h2 + k4.j_h2) / 6.0,
            state.j_ar + dz * (k1.j_ar + 2.0 * k2.j_ar + 2.0 * k3.j_ar + k4.j_ar) / 6.0,
        )
    )


def run_model(args: argparse.Namespace) -> tuple[list[LocalFields], list[State]]:
    geometry = Geometry(args.column_diameter, args.height)
    liquid = Liquid(args.metal_density, args.metal_viscosity, args.surface_tension)
    kinetics = Kinetics()

    x_in = mole_fractions_from_mass_fractions(args.y_ch4_in, args.y_ar_in, args.y_h2_in)
    if args.pressure_mode == "hydrostatic":
        p_in = hydrostatic_pressure(0.0, geometry, args.pressure_top, liquid)
    elif args.pressure_mode == "linear":
        p_in = args.pressure_bottom
    else:
        p_in = args.pressure

    c_total_in = p_in / (R_UNIVERSAL * args.temperature) / 1000.0
    j_total_in = args.superficial_velocity * c_total_in
    state = State(
        j_ch4=j_total_in * x_in["CH4"],
        j_h2=j_total_in * x_in["H2"],
        j_ar=j_total_in * x_in["Ar"],
    )
    inlet_ch4_flux = state.j_ch4

    dz = args.height / args.cells
    states: list[State] = []
    fields: list[LocalFields] = []

    for i in range(args.cells + 1):
        z = min(i * dz, args.height)
        states.append(state)
        fields.append(local_fields(z, state, inlet_ch4_flux, geometry, liquid, kinetics, args))
        if i < args.cells:
            state = rk4_step(z, state, dz, inlet_ch4_flux, geometry, liquid, kinetics, args)

    return fields, states


def write_csv(path: Path, fields: list[LocalFields], states: list[State]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(
            [
                "z_m",
                "pressure_Pa",
                "J_CH4_kmol_m2_s",
                "J_H2_kmol_m2_s",
                "J_Ar_kmol_m2_s",
                "x_CH4",
                "x_H2",
                "x_Ar",
                "C_CH4_kmol_m3",
                "C_H2_kmol_m3",
                "C_Ar_kmol_m3",
                "j_g_m_s",
                "alpha_g",
                "U_slip_m_s",
                "a_interfacial_1_m",
                "r_bulk_kmol_m3gas_s",
                "r_surface_kmol_m3reactor_s",
                "conversion",
            ]
        )
        for fld, st in zip(fields, states):
            writer.writerow(
                [
                    fld.z,
                    fld.pressure,
                    st.j_ch4,
                    st.j_h2,
                    st.j_ar,
                    fld.x_ch4,
                    fld.x_h2,
                    fld.x_ar,
                    fld.c_ch4,
                    fld.c_h2,
                    fld.c_ar,
                    fld.superficial_velocity,
                    fld.alpha_g,
                    fld.slip_velocity,
                    fld.interfacial_area,
                    fld.r_bulk,
                    fld.r_surface,
                    fld.conversion,
                ]
            )


def read_xy_file(path: Path) -> tuple[list[float], list[float]]:
    x_vals: list[float] = []
    y_vals: list[float] = []
    if not path.exists():
        return x_vals, y_vals
    for line in path.read_text().splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        parts = stripped.split()
        if len(parts) < 2:
            continue
        x_vals.append(float(parts[0]))
        y_vals.append(float(parts[1]))
    return x_vals, y_vals


def plot_reference_line(ax, data_dir: Path, filename: str, label: str, **kwargs) -> None:
    x_vals, y_vals = read_xy_file(data_dir / filename)
    if x_vals:
        ax.plot(x_vals, y_vals, label=label, **kwargs)


def write_plot(path: Path, fields: list[LocalFields], reference_data_dir: Path | None) -> None:
    cache_root = Path(tempfile.gettempdir())
    os.environ.setdefault("MPLCONFIGDIR", str(cache_root / "matplotlib-cache-bcr-1d"))
    os.environ.setdefault("XDG_CACHE_HOME", str(cache_root / "xdg-cache-bcr-1d"))
    try:
        import matplotlib.pyplot as plt
    except ImportError as exc:
        raise RuntimeError("matplotlib is not available; CSV output was still written") from exc

    z = [f.z for f in fields]
    fig, axes = plt.subplots(3, 2, figsize=(12.0, 10.0), sharex=True)

    ax = axes[0, 0]
    ax.plot(z, [100.0 * f.conversion for f in fields], lw=2.4, color="#7b2cbf", label="Python 1D")
    if reference_data_dir is not None:
        plot_reference_line(
            ax,
            reference_data_dir,
            "catalan_fig3A_catalan1040.dat",
            "Catalan model 1040 C",
            color="black",
            lw=1.7,
            ls="-",
        )
        plot_reference_line(
            ax,
            reference_data_dir,
            "catalan_fig3A_catalan1040_noncat.dat",
            "Catalan model 1040 C non-cat",
            color="#2a63c7",
            lw=1.5,
            ls=(0, (4, 4)),
        )
        plot_reference_line(
            ax,
            reference_data_dir,
            "catalan_fig3A_upham_exp1040.dat",
            "Upham exp. 1040 C",
            color="#d11f1f",
            marker="o",
            ms=4.5,
            lw=0,
            ls="none",
        )
    ax.set_ylabel("CH4 conversion (%)")
    ax.set_ylim(bottom=0.0)

    ax = axes[0, 1]
    ax.plot(z, [1000.0 * f.superficial_velocity for f in fields], lw=2.4, color="#1b9e77", label="Python 1D")
    if reference_data_dir is not None:
        plot_reference_line(
            ax,
            reference_data_dir,
            "catalan_fig3B_jg_ref.dat",
            "Catalan Fig. 3B ref.",
            color="black",
            lw=1.7,
            ls=(0, (6, 4)),
        )
    ax.set_ylabel("j_g (mm/s)")
    ax.set_ylim(bottom=0.0)

    ax = axes[1, 0]
    ax.plot(z, [f.pressure / 1000.0 for f in fields], lw=2.4, color="#b85a00", label="Python 1D")
    if reference_data_dir is not None:
        plot_reference_line(
            ax,
            reference_data_dir,
            "catalan_fig3B_p_ref_kPa.dat",
            "Catalan Fig. 3B ref.",
            color="black",
            lw=1.7,
            ls=(0, (6, 4)),
        )
    ax.set_ylabel("Pressure (kPa)")

    ax = axes[1, 1]
    ax.plot(z, [f.alpha_g for f in fields], lw=2.4, color="#1f9e77", label="Python 1D")
    if reference_data_dir is not None:
        plot_reference_line(
            ax,
            reference_data_dir,
            "catalan_fig3C_alpha_ref.dat",
            "Catalan Fig. 3C ref.",
            color="black",
            marker="o",
            ms=4.0,
            lw=0,
            ls="none",
        )
    ax.set_ylabel("alpha_g (-)")
    ax.set_ylim(bottom=0.0)

    ax = axes[2, 0]
    bubble_diameter = [6.0 * f.alpha_g / max(f.interfacial_area, 1e-300) for f in fields]
    ax.plot(z, bubble_diameter, lw=2.4, color="#2a63c7", label="Python 1D")
    if reference_data_dir is not None:
        plot_reference_line(
            ax,
            reference_data_dir,
            "catalan_fig3C_dvs_ref.dat",
            "Catalan Fig. 3C ref.",
            color="black",
            marker="o",
            ms=4.0,
            lw=0,
            ls="none",
        )
    ax.set_ylabel("d_vs (m)")
    ax.set_xlabel("Reactor height (m)")

    ax = axes[2, 1]
    ax.plot(z, [f.interfacial_area for f in fields], lw=2.4, color="#8c510a", label="Python 1D")
    if reference_data_dir is not None:
        plot_reference_line(
            ax,
            reference_data_dir,
            "catalan_fig3C_aReactive_ref.dat",
            "Catalan Fig. 3C ref.",
            color="black",
            marker="o",
            ms=4.0,
            lw=0,
            ls="none",
        )
    ax.set_ylabel("a = 6 alpha_g / d_b (1/m)")
    ax.set_xlabel("Reactor height (m)")
    ax.set_ylim(bottom=0.0)

    for ax in axes.flat:
        ax.grid(True, alpha=0.25)
        ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=220)
    plt.close(fig)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Fast 1D Catalan-Rezaei BCR diagnostic model using OpenFOAM-style closures."
    )
    parser.add_argument("--height", type=float, default=1.15, help="Reactive melt height in m.")
    parser.add_argument("--column-diameter", type=float, default=0.03, help="Column diameter in m.")
    parser.add_argument("--cells", type=int, default=1000, help="Axial integration cells.")
    parser.add_argument("--temperature", type=float, default=1313.15, help="Isothermal temperature in K.")
    parser.add_argument("--pressure-mode", choices=["hydrostatic", "constant", "linear"], default="hydrostatic")
    parser.add_argument("--pressure", type=float, default=2.0e5, help="Constant pressure for --pressure-mode constant.")
    parser.add_argument("--pressure-top", type=float, default=1.0e5, help="Top pressure for hydrostatic/linear modes.")
    parser.add_argument("--pressure-bottom", type=float, default=2.0718425e5, help="Bottom pressure for linear mode.")
    parser.add_argument("--superficial-velocity", type=float, default=5.75e-4, help="Inlet j_g in m/s.")
    parser.add_argument("--y-ch4-in", type=float, default=0.6164, help="Inlet CH4 mass fraction.")
    parser.add_argument("--y-ar-in", type=float, default=0.3836, help="Inlet Ar mass fraction.")
    parser.add_argument("--y-h2-in", type=float, default=0.0, help="Inlet H2 mass fraction.")
    parser.add_argument("--bubble-diameter", type=float, default=8.09e-3, help="Bubble diameter in m.")
    parser.add_argument(
        "--drag-model",
        choices=["tomiyama", "ishii-zuber", "schiller-naumann", "imposed-alpha"],
        default="tomiyama",
    )
    parser.add_argument("--tomiyama-a", type=float, default=24.0, help="TomiyamaCorrelated A coefficient.")
    parser.add_argument("--imposed-alpha", type=float, default=0.0028, help="Gas holdup for imposed-alpha mode.")
    parser.add_argument("--surface-reaction", choices=["on", "off"], default="on")
    parser.add_argument("--metal-density", type=float, default=9500.0, help="Liquid metal density in kg/m3.")
    parser.add_argument("--metal-viscosity", type=float, default=2.5e-3, help="Liquid metal viscosity in Pa s.")
    parser.add_argument("--surface-tension", type=float, default=0.37, help="Gas-metal surface tension in N/m.")
    parser.add_argument(
        "--output",
        type=Path,
        default=Path(__file__).resolve().with_name("catalan_1d_reactor_profiles.csv"),
        help="CSV output path.",
    )
    parser.add_argument(
        "--plot",
        type=Path,
        default=None,
        help="Optional PNG plot path.",
    )
    parser.add_argument(
        "--reference-data-dir",
        type=Path,
        default=Path(__file__).resolve().parents[1] / "CatalanRezaeiData",
        help="Directory containing Catalan/Rezaei reference .dat files for plot overlays.",
    )
    parser.add_argument(
        "--no-reference-overlays",
        action="store_true",
        help="Do not overlay Catalan/Rezaei reference curves on the PNG plot.",
    )
    return parser


def main() -> int:
    args = build_parser().parse_args()
    if args.cells < 1:
        raise SystemExit("--cells must be at least 1")
    if args.height <= 0 or args.column_diameter <= 0 or args.bubble_diameter <= 0:
        raise SystemExit("Geometry and bubble diameter must be positive")

    fields, states = run_model(args)
    write_csv(args.output, fields, states)
    if args.plot is not None:
        reference_data_dir = None if args.no_reference_overlays else args.reference_data_dir
        write_plot(args.plot, fields, reference_data_dir)

    inlet = fields[0]
    outlet = fields[-1]
    print(f"Wrote CSV: {args.output}")
    if args.plot is not None:
        print(f"Wrote PNG: {args.plot}")
    print(f"Drag model: {args.drag_model}")
    print(f"Surface reaction: {args.surface_reaction}")
    print(f"Inlet pressure: {inlet.pressure:.6g} Pa")
    print(f"Outlet pressure: {outlet.pressure:.6g} Pa")
    print(f"Outlet CH4 conversion: {100.0 * outlet.conversion:.6g} %")
    print(f"Outlet alpha_g: {outlet.alpha_g:.6g}")
    print(f"Outlet slip velocity: {outlet.slip_velocity:.6g} m/s")
    print(f"Outlet interfacial area: {outlet.interfacial_area:.6g} 1/m")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
