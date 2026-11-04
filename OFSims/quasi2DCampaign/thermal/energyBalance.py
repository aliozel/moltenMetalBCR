#!/usr/bin/env python3
"""Energy balance and efficiency of the molten-metal bubble reactor (step 2 of the heat-supply analysis).

Per mole of methane fed (feed 80 % CH4 / 20 % Ar at T0 = 298.15 K, reactor at T, conversion X):
  reactor duty        q_R   = X dH_r(T)                       (feed preheated to T, products leave at T)
  feed preheat        q_pre = sum_i y_i/y_CH4 [h_i(T) - h_i(T0)]
  product sensible    q_out = (1-X) h_CH4 + 2X h_H2 + X h_C + (y_Ar/y_CH4) h_Ar     (h relative to T0)
Three heat-recovery limits are reported: none (q_R + q_pre), ideal recuperation of the product sensible
heat into the feed (q_R + max(q_pre - q_out, 0)), and the reactor duty alone.
Efficiency on a lower-heating-value basis: eta = 2X LHV_H2 / (LHV_CH4 + q_in).

Thermochemistry: NIST-JANAF (Chase 1998) Shomate fits for CH4, H2 and Ar (NIST Chemistry WebBook);
graphite H - H(298.15 K) from JANAF table C-002 (linear interpolation).
"""
import argparse

M_H2 = 2.01588e-3            # kg/mol
LHV_H2 = 241.83e3            # J/mol (H2O vapour)
LHV_CH4 = 802.3e3            # J/mol
DHF_CH4 = -74.8731e3         # J/mol, formation enthalpy of CH4 at 298.15 K
Y_CH4, Y_AR = 0.8, 0.2

SHOMATE = {   # (Tmin, Tmax, A, B, C, D, E, F, H), t = T/1000, H - H298 = A t + B t2/2 + C t3/3 + D t4/4 - E/t + F - H (kJ/mol)
    "CH4": [(298.0, 1300.0, -0.703029, 108.4773, -42.52157, 5.862788, 0.678565, -76.84376, -74.87310),
            (1300.0, 6000.0, 85.81217, 11.26467, -2.114146, 0.138190, -26.42221, -153.5327, -74.87310)],
    "H2": [(298.0, 1000.0, 33.066178, -11.363417, 11.432816, -2.772874, -0.158558, -9.980797, 0.0),
           (1000.0, 2500.0, 18.563083, 12.257357, -2.859786, 0.268238, 1.977990, -1.147438, 0.0)],
    "Ar": [(298.0, 6000.0, 20.78600, 2.825911e-7, -1.464191e-7, 1.092131e-8, -3.661371e-8, -6.197350, 0.0)],
}
GRAPHITE = [(298.15, 0.0), (1000.0, 11.795), (1200.0, 16.240), (1300.0, 18.539), (1400.0, 20.879)]   # K, kJ/mol


def h(species, T):
    """Sensible enthalpy H(T) - H(298.15 K), J/mol."""
    if species == "C":
        for (T1, h1), (T2, h2) in zip(GRAPHITE, GRAPHITE[1:]):
            if T1 <= T <= T2:
                return 1e3 * (h1 + (h2 - h1) * (T - T1) / (T2 - T1))
        raise ValueError(f"graphite table covers 298-1400 K, not {T}")
    for (T1, T2, A, B, C, D, E, F, H) in SHOMATE[species]:
        if T1 - 1e-9 <= T <= T2 + 1e-9:
            t = T / 1000.0
            return 1e3 * (A * t + B * t**2 / 2 + C * t**3 / 3 + D * t**4 / 4 - E / t + F - H)
    raise ValueError(f"{species}: no Shomate range for {T} K")


def dH_r(T):
    """Reaction enthalpy of CH4 -> C(graphite) + 2 H2 at T, J/mol."""
    return -DHF_CH4 + h("C", T) + 2 * h("H2", T) - h("CH4", T)


def balance(T, X, n_ch4=None, D=None, H=1.15):
    """Energy demand per mole of CH4 fed and, if the molar feed n_ch4 (mol/s) and the column diameter D
    (m) are given, the reactor duty and the heat fluxes through the cross-section and the side wall."""
    q_R = X * dH_r(T)
    q_pre = h("CH4", T) + Y_AR / Y_CH4 * h("Ar", T)
    q_out = (1 - X) * h("CH4", T) + 2 * X * h("H2", T) + X * h("C", T) + Y_AR / Y_CH4 * h("Ar", T)
    q_rec = q_R + max(q_pre - q_out, 0.0)
    r = dict(T=T, X=X, dH_r=dH_r(T), q_R=q_R, q_pre=q_pre, q_out=q_out)
    for tag, q in (("duty", q_R), ("recup", q_rec), ("none", q_R + q_pre)):
        r[f"kWh_per_kgH2_{tag}"] = q / (2 * X * M_H2) / 3.6e6
        r[f"eta_{tag}"] = 2 * X * LHV_H2 / (LHV_CH4 + q)
    r["kgC_per_kgH2"] = 12.011e-3 / (2 * M_H2)
    if n_ch4 is not None and D is not None:
        A = 3.141592653589793 * D**2 / 4
        r["Q_R_W"] = n_ch4 * q_R
        r["q_cross_kWm2"] = n_ch4 * q_R / A / 1e3
        r["q_wall_kWm2"] = n_ch4 * q_R / (3.141592653589793 * D * H) / 1e3
        r["H2_kg_per_day"] = 2 * X * n_ch4 * M_H2 * 86400
    return r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--T", type=float, default=1313.15)
    ap.add_argument("--X", type=float, nargs="+", default=[0.5, 0.86, 0.95, 1.0])
    ap.add_argument("--nCH4", type=float, help="molar CH4 feed, mol/s")
    ap.add_argument("--D", type=float, help="column diameter, m")
    a = ap.parse_args()
    print(f"T = {a.T} K: dH_r = {dH_r(a.T) / 1e3:.2f} kJ/mol (298.15 K: {-DHF_CH4 / 1e3:.2f}); "
          f"h_CH4 {h('CH4', a.T) / 1e3:.2f}, h_H2 {h('H2', a.T) / 1e3:.2f}, h_C {h('C', a.T) / 1e3:.2f}, "
          f"h_Ar {h('Ar', a.T) / 1e3:.2f} kJ/mol")
    for X in a.X:
        r = balance(a.T, X, a.nCH4, a.D)
        s = (f"X = {X:.2f}: duty {r['q_R'] / 1e3:.1f} kJ/molCH4; kWh/kgH2 duty {r['kWh_per_kgH2_duty']:.2f}, "
             f"recup {r['kWh_per_kgH2_recup']:.2f}, none {r['kWh_per_kgH2_none']:.2f}; eta duty "
             f"{r['eta_duty']:.3f}, recup {r['eta_recup']:.3f}, none {r['eta_none']:.3f}")
        if "Q_R_W" in r:
            s += f"; Q_R {r['Q_R_W']:.1f} W, {r['q_cross_kWm2']:.2f} kW/m2 cross-section, {r['q_wall_kWm2']:.2f} kW/m2 wall"
        print(s)


if __name__ == "__main__":
    main()
