# AkitaYoshidaDiameter

Custom OpenFOAM 13 `diameterModel` for multiphaseEuler providing:

```
diameterModel   AkitaYoshida;
```

## What it does

Evaluates the volume-surface (Sauter) mean bubble diameter from the
empirical correlation of Akita & Yoshida (1974), the bubble-size closure
used by Catalan & Rezaei (2022), Eq. (23):

    dvs/D = 26 * Bo^-0.50 * Ga^-0.12 * Fr^-0.12

    Bo = g*D^2*rhol/sigma          (constant)
    Ga = g*D^3/nul^2               (constant)
    Fr = jg/sqrt(g*D),  jg = alpha*|U|   (local, varies with expansion)

The correlation represents the equilibrium between bubble coalescence and
breakup in the bulk of a bubble column: dvs ~ jg^-0.12, so the diameter
DECREASES as the gas expands up the column. This is the opposite limit to
the number-conserving PBE expansion mechanism (no breakup/coalescence).

The model inherits `diameterModels::spherical`, so `Av() = 6*alpha/d` and
it is fully compatible with the `irreversiblePhaseSpecificSurfaceArrhenius`
custom reaction rate (`BCR/src/phaseSpecificSurfaceReactions`), which then
uses a_g = 6/dvs — identical to Catalan's Eq. (22).

The `d.<phase>` field is registered and written (AUTO_WRITE), so existing
`d.gas` sampling works unchanged. The field is refreshed once per time
step (`phaseModel::correct()`), with a lazy first evaluation because `U`
is not yet constructed when the diameterModel is built.

## Usage

```
gas
{
    type            reactingPhaseModel;

    diameterModel   AkitaYoshida;
    AkitaYoshidaCoeffs
    {
        D       0.03;       // column diameter [m]            (required)
        rhol    9500;       // liquid density [kg/m^3]        (required)
        nul     2.6316e-7;  // liquid kin. viscosity [m^2/s]  (required)
        sigma   0.37;       // surface tension [N/m]          (required)

        d0      8.09e-3;    // initial diameter [m]      (default: dMax)
        dMin    1e-3;       // clamp [m]                 (default: 1e-4)
        dMax    2e-2;       // clamp [m]                 (default: 2e-2)
        jgMin   1e-6;       // Fr floor [m/s]            (default: 1e-6)
    }
}
```

Liquid properties are constants in the dict (consistent with rhoConst /
const-transport melts). `jgMin` keeps Fr^-0.12 bounded where jg -> 0
(freeboard, walls); together with dMax this makes degenerate regions
harmless.

Validity (compiled by Catalan & Rezaei from Akita & Yoshida 1973, 1974):
Bo = 7.98e2 - 4.85e4, Ga = 6.25e6 - 1.79e12, Fr = 8e-4 - 1.35e-1.
NOTE: the D = 0.03 m NiBi column gives Bo ~ 227 — below the validated
range; this case reproduces Catalan's closure, it does not independently
validate it.

## Build (inside the OpenFOAM VM)

```sh
cd /home/ubuntu/OFs/codes/BCR/src/AkitaYoshidaDiameter
wmake libso
```

Installs `libAkitaYoshidaDiameter.so` into `$FOAM_USER_LIBBIN`. Load in
a case with:

```
libs ("libAkitaYoshidaDiameter.so");
```

## References

- Akita K, Yoshida F. Ind Eng Chem Process Des Dev 1974;13:84-91.
  doi:10.1021/i260049a016
- Akita K, Yoshida F. Ind Eng Chem Process Des Dev 1973;12:76-80.
  doi:10.1021/i260045a015
- Catalan LJJ, Rezaei E. Int J Hydrogen Energy 2022;47:7547-7568.
