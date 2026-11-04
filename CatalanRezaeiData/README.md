# Catalan-Rezaei Figure Reference Data

This folder stores persistent (cleanCase-safe) digitized data used by:

- `compare_catalan_fig3.py`

Files:

- `catalan_fig3A_reference.dat` (combined multi-series file)
- `catalan_fig3A_catalan1040.dat`
- `catalan_fig3A_catalan1065.dat`
- `catalan_fig3A_catalan1040_noncat.dat`
- `catalan_fig3A_upham_exp1040.dat`
- `catalan_fig3A_upham_exp1065.dat`
- `catalan_fig3B_reference.dat` (combined multi-series file)
- `catalan_fig3B_jg_ref.dat`
- `catalan_fig3B_p_ref_kPa.dat`
- `catalan_fig3C_reference.dat` (combined multi-series file)
- `catalan_fig3C_alpha_ref.dat`
- `catalan_fig3C_dvs_ref.dat`
- `catalan_fig3C_aReactive_ref.dat`
- `catalan_fig3C_aSurface_ref_cm2.dat`

Notes:

- Values are manually digitized from shared Fig. 3A, Fig. 3B and Fig. 3C screenshots.
- They are suitable for trend comparison/calibration, not pixel-perfect reproduction.
- For Fig. 3C:
  - `alpha_ref` is stored as fraction (dimensionless), digitized from gas holdup (%) / 100.
  - `dvs_ref` is stored in m, digitized from cm / 100.
  - `aReactive_ref` is stored in 1/m as `6*alpha_ref/dvs_ref` for OpenFOAM comparison consistency.
  - `aSurface_ref_cm2` stores the direct black-curve left-axis values from the figure.
