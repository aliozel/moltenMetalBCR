# kOmegaSSTBIT

Custom OpenFOAM 13 RAS model providing:

```
model    kOmegaSSTBIT;
```

k-omega SST for the **continuous phase** of a dispersed bubbly flow, extended
with the bubble-induced turbulence (BIT) source terms of **Ma et al. (2017)**
in the form applied by **Liao et al. (2019)** (HZDR baseline model):

```
Sk     = Ck |F_D| |u_d - u_c| = Ck K |ur|^2        [kg m^-1 s^-3]
Seps   = Ceps Sk / tauB,  tauB = d/|ur|            [kg m^-1 s^-4]
Somega = Seps/(betaStar k) - (omega/k) Sk
```

with the DNS-calibrated pre-factors

```
Ck   = min(0.18 Rep^0.23, 1)
Ceps = 0.3 CD
```

## Why (and why not the stock models)

The stock OF13 BIT-capable models `mixtureKEpsilon` and `LaheyKEpsilon` call
`phaseSystem::otherPhase()`, which raises a FatalError in systems with more
than two phases — unusable for the three-phase (gas + metal + solid) BCR
cases. This model instead follows the `kOmegaSSTSato` pattern: an optional
`dispersedPhases` word list selects the phases contributing BIT (default:
all moving phases other than the continuous one). Dispersed phases without
a dispersed drag model with respect to the continuous phase are skipped.

- Drag work uses the case's own drag model: `Sk = Ck*drag.K()*sqr(magUr)`.
- `CD |ur| = CdRe()*nu_c/d`, hence `Seps = Ceps0*CdRe()*nu_c/d^2*Sk`
  (no division by |ur|).
- Slip velocity is regularised with `magUrMin` (default 1e-6 m/s).
- The turbulent viscosity is the standard SST one (no Sato eddy-viscosity
  addition), consistent with Liao et al. (2019).
- The sources are weighted by the continuous-phase fraction and switched
  off where it falls below `alphaInversion` (default 0.5). Without this,
  the dispersed-drag work evaluated in the freeboard/interface region
  (where the gas becomes continuous) produces unphysical k spikes
  (observed: k up to 6e8 m^2/s^2 in the interface cells of the 1D BCR
  smoke test; with the cutoff: k <= 2.2e-5 everywhere). This does not
  affect the bubbly regime (alpha_c ~ 1).

References:
- Ma, Santarelli, Ziegenhein, Lucas, Fröhlich, Phys. Rev. Fluids 2 (2017)
  034301.
- Liao, Ma, Krepper, Lucas, Fröhlich, Chem. Eng. Sci. 202 (2019) 55-69.

## Build (inside the OpenFOAM VM)

```sh
cd /home/ubuntu/OFs/codes/BCR/src/kOmegaSSTBIT   # or ~/OFs/codes/kOmegaSSTBIT
wmake libso
```

Installs `libkOmegaSSTBIT.so` into `$FOAM_USER_LIBBIN`.

Verify registration:

```sh
foamToC -libs '("libkOmegaSSTBIT.so")' -table RASphaseCompressibleMomentumTransportModel
```

## Use in a case

`system/controlDict`:

```
libs ("libkOmegaSSTBIT.so");
```

`constant/momentumTransport.metal`:

```
simulationType  RAS;

RAS
{
    model           kOmegaSSTBIT;
    turbulence      on;
    printCoeffs     on;

    kOmegaSSTBITCoeffs
    {
        dispersedPhases (gas);   // BIT from gas bubbles only
        Ck0             0.18;
        nCk             0.23;
        CkMax           1.0;
        Ceps0           0.3;
        alphaInversion  0.5;
        magUrMin        1e-6;
    }
}
```

Requires `k.metal` and `omega.metal` fields in `0/` with wall functions
(`kqRWallFunction` / `omegaWallFunction`, `nutkWallFunction` for `nut.metal`).
