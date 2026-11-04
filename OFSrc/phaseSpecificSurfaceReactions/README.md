# phaseSpecificSurfaceReactions

Custom OpenFOAM 13 reaction rate library providing:

```
type    irreversiblePhaseSpecificSurfaceArrhenius;
```

## Why

The stock `irreversiblePhaseSurfaceArrhenius` computes

```
k = A*T^beta*exp(-Ta/T) * Av,    Av = 6*alpha/d   [1/m, per mixture volume]
```

It was designed for a continuous carrier phase (alpha ~ 1) reacting at the
surface of a dilute dispersed phase (cf. the `titaniaSynthesisSurface`
tutorial: vapor reacts at particle surfaces). When the reaction instead
happens *inside* the dispersed gas phase at its own surface — catalytic
CH4 decomposition at the bubble–melt interface — the phase species
equation (`MulticomponentPhaseModel::YiEqn`) already multiplies the rate
by `alpha_g`. Using `Av` directly therefore counts the gas fraction twice
(source ~ alpha_g^2), under-predicting the surface reaction by a factor
~1/alpha_g (~350x at alpha_g = 0.0028).

This library divides the diameter model's `Av()` by the phase fraction:

```
k = A*T^beta*exp(-Ta/T) * Av/max(alpha, residualAlpha) = ks(T) * 6/d
```

so the rate is per unit *gas* volume, and the YiEqn's `alpha_g` factor
recovers the physical interfacial source

```
r = ks(T) * (6*alpha_g/d_vs) * c_CH4   [kmol/(m3_reactor s)]
```

with the local Sauter mean diameter `d_vs(x,t)` from the population
balance (works with any diameterModel: velocityGroup, constant,
isothermal, ...).

## Confining the reaction to the molten metal
The specific surface area `6/d` describes bubbles surrounded by the
continuous (metal) phase. Where the gas itself is continuous, above the
free surface of a column with a gas headspace, no such interface exists,
yet the expression would let the remaining methane react at bubble rates
while the gas drifts slowly to the outlet. With the optional entries
```
continuousPhase     metal;   // phase at whose interface the reaction occurs
alphaContinuousMin  0.3;     // rate factor 0 below this metal fraction
alphaContinuousMax  0.7;     // rate factor 1 above this metal fraction
```
the rate is multiplied by a factor that ramps linearly from 0 to 1 between
the two metal fractions. The defaults 0.3 and 0.7 are the minPartly/minFully-
ContinuousAlpha thresholds of OpenFOAM's linear blending, so the reaction uses
the same definition of a continuous metal phase as the interfacial force models. In bubbly flow the metal fraction exceeds
`alphaContinuousMax` everywhere, so the bulk rate is unchanged (the kinetic
parameters are untouched); only the surface cells and the headspace are
affected. Without `continuousPhase` the behaviour is the original one.

## Build (inside the OpenFOAM VM)

```sh
cd /home/ubuntu/OFs/codes/BCR/src/phaseSpecificSurfaceReactions
wmake libso
```

Installs `libphaseSpecificSurfaceReactions.so` into `$FOAM_USER_LIBBIN`.

If the compiler cannot find `phaseSystem.H`, generate the module's
lnInclude first:

```sh
wmakeLnInclude $WM_PROJECT_DIR/applications/modules/multiphaseEuler/phaseSystem
```

## Use in a case

`system/controlDict`:

```
libs    ("libphaseSpecificSurfaceReactions.so");
```

`constant/reactions.gas`:

```
decompositionAtSurface
{
    type        irreversiblePhaseSpecificSurfaceArrhenius;
    reaction    "CH4 = C_s + 2H2";
    A           7.881273e4;             // ks prefactor [m/s], Upham et al.
    beta        0.0;
    Ta          25016.649848887017;     // [K]
    phase       gas;
}
```

`A` is the true surface-velocity prefactor (m/s) — do NOT pre-multiply by
6/d as in the `irreversibleArrhenius` workaround.

## Sanity check (Catalan NiBi 1040C)

At T = 1313.15 K: ks = 7.881273e4 * exp(-25016.65/1313.15) = 4.2e-4 m/s.
With d_vs = 8.09e-3 m: ks*6/d_vs = 0.312 1/s — identical to the
`irreversibleArrhenius` fallback A_eff = 5.8452e7 1/s at the same T:
5.8452e7 * exp(-19.051) = 0.312 1/s. Expected outlet conversion ~86%
(Catalan catalytic), vs ~34% with the surface reaction broken.
