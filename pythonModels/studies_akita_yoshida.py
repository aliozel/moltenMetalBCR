"""Reduced-order model with the Akita-Yoshida diameter evaluated from the local superficial velocity
(as in Catalan & Rezaei 2022), for the laboratory column and the wider columns: the value the manuscript
quotes in section 4.3 for D = 0.10 m at the laboratory gas velocity."""
import importlib.util
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("studies_1d", HERE / "studies_1d.py")
st = importlib.util.module_from_spec(spec)
sys.modules["studies_1d"] = st
spec.loader.exec_module(st)
crm = st.crm

rho, mu, sig, g = 9500.0, 2.5e-3, 0.37, 9.81
nu = mu / rho
R_UNIVERSAL = crm.R_UNIVERSAL


def ay(D, jg):
    NBo, NGa, NFr = g * D * D * rho / sig, g * D ** 3 / nu ** 2, jg / math.sqrt(g * D)
    return D * 26 * NBo ** -0.5 * NGa ** -0.12 * NFr ** -0.12


orig = crm.local_fields


def patched(z, state, inlet_ch4_flux, geometry, liquid, kinetics, args):
    p = crm.hydrostatic_pressure(z, geometry, args.pressure_top, liquid)
    c_total = p / (R_UNIVERSAL * args.temperature) / 1000.0
    jg = state.total / c_total
    args.bubble_diameter = ay(args.column_diameter, jg)
    return orig(z, state, inlet_ch4_flux, geometry, liquid, kinetics, args)


def interp(fields, z, key):
    zs = [f.z for f in fields]
    i = min(range(len(zs)), key=lambda k: abs(zs[k] - z))
    return getattr(fields[i], key)


T0, T1 = 1313.15, 1338.15
for drag in ("tomiyama", "ishii-zuber"):
    for D in (0.03, 0.10, 0.30, 0.50):
        for jg in (5.75e-4, 11.5e-3):
            if D == 0.03 and jg > 1e-3:
                continue
            crm.local_fields = patched
            try:
                f = st.run(drag_model=drag, column_diameter=D, superficial_velocity=jg)
            finally:
                crm.local_fields = orig
            db0, db1 = 1000 * 6 * f[0].alpha_g / f[0].interfacial_area, 1000 * 6 * f[-1].alpha_g / f[-1].interfacial_area
            am = sum(x.alpha_g for x in f if x.z <= 1.10) / len([x for x in f if x.z <= 1.10])
            print(f"{drag:12s} D {D:.2f} jg {1000 * jg:6.3f}: d_vs {db0:.2f} -> {db1:.2f} mm, X(1.10) {100 * interp(f, 1.10, 'conversion'):5.1f} "
                  f"X(1.15) {100 * f[-1].conversion:5.1f}  alpha mean {am:.4f}")
    # fixed 8.09 mm reference at D = 0.10 (the ROM does not depend on D otherwise)
    f = st.run(drag_model=drag, column_diameter=0.10)
    print(f"{drag:12s} fixed 8.09 mm: X(1.10) {100 * interp(f, 1.10, 'conversion'):5.1f} X(1.15) {100 * f[-1].conversion:5.1f}")
