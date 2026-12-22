# Curved Cosmologies

```@meta
CurrentModule = BackgroundCosmology
```

Pass `Ωₖ` to [`cosmology`](@ref) (or construct [`LCDM`](@ref), [`WCDM`](@ref), or
[`W0WaCDM`](@ref) directly) to include spatial curvature. Positive `Ωₖ` gives an open
universe and negative `Ωₖ` gives a closed one.

## Open, flat, and closed models

```@example curvature
using BackgroundCosmology

flat = cosmology(; H₀ = 67.0, Ωₘ = 0.315)
open_c = cosmology(; H₀ = 67.0, Ωₘ = 0.315, Ωₖ = 0.05)
closed_c = cosmology(; H₀ = 67.0, Ωₘ = 0.315, Ωₖ = -0.05)

z = 1.0
(;
    open_dM = comoving_transverse_distance(open_c, z),
    flat_dM = comoving_transverse_distance(flat, z),
    closed_dM = comoving_transverse_distance(closed_c, z),
)
```

For flat models, `d_M = d_c`. With curvature, [`comoving_radial_distance`](@ref) measures
distance along the line of sight (`d_c`), while [`comoving_transverse_distance`](@ref) gives
`d_M`:

- Open (`Ωₖ > 0`): ``d_M = (d_h / \sqrt{\Omega_k}) \sinh(\sqrt{\Omega_k}\, d_c / d_h)``
- Closed (`Ωₖ < 0`): ``d_M = (d_h / \sqrt{-\Omega_k}) \sin(\sqrt{-\Omega_k}\, d_c / d_h)``

[`angular_diameter_distance`](@ref), [`luminosity_distance`](@ref), [`distmod`](@ref), and
[`comoving_volume_element`](@ref) all build on `d_M`. [`comoving_volume`](@ref) returns the
full-sky volume of the curved ball of radius `d_c`.

```@example curvature
(;
    d_c = comoving_radial_distance(open_c, z),
    d_M = comoving_transverse_distance(open_c, z),
    d_A = angular_diameter_distance(open_c, z),
    d_L = luminosity_distance(open_c, z),
    V_c = comoving_volume(open_c, z),
    dV_dz_dΩ = comoving_volume_element(open_c, z),
    Ωₖ = Ωₖ(open_c),
)
```

## Geometry as a type parameter

The spatial geometry is the type parameter of [`AbstractCosmology`](@ref):

- Flat models are `LCDM{Flat}` (alias [`FlatLCDM`](@ref)), `WCDM{Flat}`
  ([`FlatWCDM`](@ref)), and `W0WaCDM{Flat}` ([`FlatW0WaCDM`](@ref)).
- Curved models are `LCDM{Curved{T}}`, `WCDM{Curved{T}}`, and `W0WaCDM{Curved{T}}`.

Methods can therefore dispatch on flat or curved geometries directly:

```@example curvature
is_flat(::AbstractCosmology{BackgroundCosmology.Flat}) = true
is_flat(::AbstractCosmology{<:BackgroundCosmology.Curved}) = false

(is_flat(flat), is_flat(open_c), is_flat(closed_c))
```

The sign of `Ωₖ` is a runtime value rather than a type parameter, so a sampler can cross
`Ωₖ = 0` without changing types. Internally, the curvature functions switch smoothly to
power series near `Ωₖ = 0` using `ifelse`, keeping both automatic differentiation and
[Reactant](reactant.md) tracing smooth across zero.

## Hyperparameter `NamedTuple` constructors

When passing sampler hyperparameters as a `NamedTuple`, extra keys are ignored and the
presence of `:Ωₖ` selects the curved type—even if its value is zero:

```@example curvature
(;
    inferred_flat = typeof(cosmology((H₀ = 67.0, Ωₘ = 0.315, Ξ₀ = 1.2))),
    inferred_curved = typeof(cosmology((H₀ = 67.0, Ωₘ = 0.315, Ωₖ = 0.0))),
    forced_flat = FlatLCDM((H₀ = 67.0, Ωₘ = 0.315, Ωₖ = 0.1)),
)
```

`FlatLCDM` (and `FlatWCDM`, `FlatW0WaCDM`) ignore `:Ωₖ` if present; curved constructors
require it.

## Edge cases in closed models

Two unphysical or geometric regimes are not validated ahead of time:

1. **Bounce (`E² < 0`).** Strongly closed, low-matter models (for example `Ωₘ = 0.05`,
   `Ωₖ = -0.3`) have `E(z)² < 0` at some redshift and have no Big Bang. Evaluating `E` or
   an integral that reaches that region throws a `DomainError` on the host (and produces
   `NaN` under Reactant).
2. **Equator and antipode.** In closed models, `d_M` reaches a maximum at the equator and
   decreases beyond it, becoming negative past the antipode. At negative `d_M`,
   [`distmod`](@ref) throws a `DomainError`.
