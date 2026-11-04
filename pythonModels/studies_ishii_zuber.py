"""ROM with the Ishii-Zuber drag of the 3D model (1040 and 1065 C) -> manuscriptCES/data, plus the comparison
numbers for section 4.1/4.2 and the oblate-spheroid area ratio for the spherical-area remark."""
import importlib.util
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "manuscriptCES" / "data"
spec = importlib.util.spec_from_file_location("studies_1d", HERE / "studies_1d.py")
st = importlib.util.module_from_spec(spec)
sys.modules["studies_1d"] = st
spec.loader.exec_module(st)

T0, T1 = 1313.15, 1338.15
jg0 = 5.75e-4


def prof_row(x):
    return (x.z, x.pressure / 1000, 1000 * x.superficial_velocity, x.alpha_g, x.interfacial_area,
            100 * x.conversion, 1000 * 6 * x.alpha_g / x.interfacial_area)


def interp(fields, z, key):
    zs = [f.z for f in fields]
    i = min(range(len(zs)), key=lambda k: abs(zs[k] - z))
    return getattr(fields[i], key)


def stats(f, label):
    sel = [x for x in f if x.z <= 1.10]
    am = sum(x.alpha_g for x in sel) / len(sel)
    aam = sum(x.interfacial_area for x in sel) / len(sel)
    us_in = f[0].superficial_velocity / f[0].alpha_g
    print(f"{label:28s} X(1.10) {100 * interp(f, 1.10, 'conversion'):6.2f}  X(1.15) {100 * f[-1].conversion:6.2f}"
          f"  alpha mean {am:.5f} alpha(1.10) {interp(f, 1.10, 'alpha_g'):.5f}  a mean {aam:.3f} a(1.10) {interp(f, 1.10, 'interfacial_area'):.3f}"
          f"  u_s,in {us_in:.3f}  alpha_in {f[0].alpha_g:.5f}")
    return am, aam


runs = {}
for drag in ("tomiyama", "ishii-zuber"):
    for T, tag in ((T0, "1040"), (T1, "1065")):
        f = st.run(drag_model=drag, temperature=T, superficial_velocity=jg0 * T / T0)
        runs[(drag, tag)] = f
        stats(f, f"{drag} {tag}")
    fn = st.run(drag_model=drag, surface_reaction="off")
    print(f"{drag} 1040 non-catalytic X(1.15) {100 * fn[-1].conversion:.2f}")

for tag, name in (("1040", "model1d_profiles_IZ.dat"), ("1065", "model1d_profiles_IZ_1065.dat")):
    f = runs[("ishii-zuber", tag)]
    st.write(DATA / name, "z p_kPa jg_mms alpha a_1m conv_pct dvs_mm", [prof_row(x) for x in f[::10]] + [prof_row(f[-1])])
    print("wrote", name)

# 3D laboratory column for the same numbers


def table(p):
    lines = [l.split() for l in Path(p).read_text().splitlines() if l.strip()]
    h = lines[0]
    return [{k: float(v) for k, v in zip(h, r)} for r in lines[1:]]


for tag in ("1040", "1065"):
    a3 = table(DATA / "c3D" / f"c3D_upham_T{tag}_BITCB_axial.dat")
    am = sum(r["alpha"] for r in a3) / len(a3)
    aam = sum(r["a_1m"] for r in a3) / len(a3)
    top = a3[-1]
    print(f"3D {tag}: alpha mean {am:.5f} top(y={top['y']}) {top['alpha']:.5f}  a mean {aam:.3f} top {top['a_1m']:.3f}  X top {top['X_pct']:.2f}")
    f = runs[("ishii-zuber", tag)]
    # ratio of 3D a to IZ-ROM a along the height, lower half and upper part
    ratios = [(r["y"], r["a_1m"] / interp(f, r["y"], "interfacial_area")) for r in a3]
    lo = [v for y, v in ratios if 0.05 <= y <= 0.575]
    hi = [v for y, v in ratios if y > 0.75]
    print(f"   a3D/aROM-IZ lower half {min(lo):.3f}-{max(lo):.3f}, above 0.75 m {min(hi):.3f}-{max(hi):.3f}")
    ratios = [(r["y"], r["alpha"] / interp(f, r["y"], "alpha_g")) for r in a3]
    lo = [v for y, v in ratios if 0.05 <= y <= 0.575]
    hi = [v for y, v in ratios if y > 0.75]
    print(f"   alpha3D/alphaROM-IZ lower half {min(lo):.3f}-{max(lo):.3f}, above 0.75 m {min(hi):.3f}-{max(hi):.3f}")

# oblate spheroid surface relative to the equal-volume sphere, Wellek aspect ratio E = 1/(1 + 0.163 Eo^0.757)
rho, sig, g = 9500.0, 0.37, 9.81
for d_mm in (6.0, 6.4, 8.09, 9.0, 10.7):
    Eo = rho * g * (d_mm / 1000) ** 2 / sig
    E = 1 / (1 + 0.163 * Eo ** 0.757)
    e = math.sqrt(1 - E * E)
    ratio = (2 + (E * E / e) * math.log((1 + e) / (1 - e))) / (4 * E ** (2 / 3))
    print(f"d {d_mm:5.2f} mm  Eo {Eo:5.1f}  E {E:.2f}  S/S_sphere {ratio:.3f}")

# mesh spreads (max-min)/baseline for the mesh table
S = {r["case"]: r for r in [dict(zip(l.split(), l.split())) for l in []]}
rows = [l.split() for l in (DATA / "c3D" / "c3D_summary.dat").read_text().splitlines() if l.strip()]
h = rows[0]
S = {r[0]: {k: v for k, v in zip(h, r)} for r in rows[1:]}
for jg in ("jg0p575", "jg11p5"):
    for lev in ("lam", "BIT", "BITCB"):
        X = [float(S[f"c3D_D100_{jg}_{lev}{dx}"]["X_pct"]) for dx in ("", "_dx7p1", "_dx5")]
        print(f"{jg} {lev:5s} X {X}  spread {(max(X) - min(X)):.2f} pts = {(max(X) - min(X)) / X[0] * 100:.1f} %  |X5-X10| {abs(X[2] - X[0]):.2f} = {abs(X[2] - X[0]) / X[0] * 100:.1f} %")
