# Getting Started

```@meta
CurrentModule = Hubble
```

## Installation

On Julia 1.12 or later, install directly from GitHub:

```julia
using Pkg
Pkg.add(url = "https://github.com/binado/AbstractQuadratureRules.jl")  # not yet registered
Pkg.add(url = "https://github.com/binado/Hubble.jl")
```

## Models and observables

[`cosmology`](@ref) returns the default flat ΛCDM model (Planck 2018) when called with no
arguments. Supply `w0` for wCDM, or both `w0` and `wa` for w₀wₐCDM. Models are flat unless
you pass `Ωₖ`.

```@example basics
using Hubble

c = cosmology(; H₀ = 67.0, Ωₘ = 0.315, w0 = -0.9, wa = 0.2)
z = 1.0

(;
    E = E(c, z),
    luminosity_distance_mpc = luminosity_distance(c, z),
    comoving_radial_distance_mpc = comoving_radial_distance(c, z),
    comoving_volume_element = comoving_volume_element(c, z),
    age_gyr = age(c),
    lookback_time_gyr = lookback_time(c, z),
)
```

You can also construct a model from a `NamedTuple` of hyperparameters. Extra keys are
ignored, which lets you pass a sampler's full parameter tuple directly:

```@example basics
cosmology((H₀ = 67.0, Ωₘ = 0.315, Ξ₀ = 1.2))
```

## Units and constants

By default, all functions take and return plain numbers with no unit wrappers:

- `H₀` and [`hubble_parameter`](@ref) are in km/s/Mpc.
- Distances are in Mpc; [`comoving_volume`](@ref) is in Mpc³.
- [`comoving_volume_element`](@ref) is **per steradian** (Mpc³ sr⁻¹). Redshift-population
  codes such as [GWDistributions.jl](https://github.com/binado/GWDistributions.jl) expect
  the all-sky `dV_c/dz`, which is `4π * comoving_volume_element(c, z)`.
- Times ([`age`](@ref), [`lookback_time`](@ref), [`hubble_time`](@ref)) are in Gyr.
  [`redshift_at_lookback_time`](@ref) inverts the lookback time.

Cosmic times convert megaparsecs to meters with the IAU parsec (the same value as LAL's
`LAL_PC_SI`). Comoving distances are computed from `c / H₀` directly in Mpc, so that
conversion factor cancels.

### Units

The type of `H₀` selects the units: a plain number gives plain results, and a
[DynamicQuantities.jl](https://github.com/SymbolicML/DynamicQuantities.jl) quantity gives
quantities back. The `us"..."` string macro is re-exported, so there is nothing else to load:

```@example units
using Hubble

c = cosmology(; H₀ = 67.66us"km/s/Constants.Mpc")

(;
    luminosity_distance = luminosity_distance(c, 1.0),
    in_gpc = luminosity_distance(c, 1.0) |> us"Constants.Gpc",
    age = age(c),
)
```

- `H₀` can be in any unit of inverse time, written with `u"..."` or `us"..."`; anything else
  throws a `DimensionError`.
- Results are always symbolic quantities: km/s/Mpc, Mpc, Mpc³ and Gyr. Convert them
  afterwards with `|>`. For `uconvert`, `ustrip` or `u"..."`, load DynamicQuantities.jl too.
- [`E`](@ref), [`w`](@ref) and [`distmod`](@ref) stay plain numbers, as do redshifts.
- [`comoving_volume_element`](@ref) comes back in Mpc³ without `sr`, which is dimensionless
  in DynamicQuantities, so units cannot catch a missing `4π`.
- Quantities are not supported under Reactant.

The Hubble constant in s⁻¹ is a unit conversion:

```@example units
using DynamicQuantities

(;
    from_quantity = uconvert(us"s^-1", H₀(c)),
    from_number = ustrip(u"s^-1", 67.66u"km/s/Constants.Mpc"), # a plain Float64
)
```

## Solving on a grid

When evaluating many redshifts at the same cosmological parameters, tabulate once with
[`solve`](@ref):

```@example basics
grid = range(0.0, 2.0; length = 201)
sol = solve(c; grid)

(;
    d_L_at_z1 = luminosity_distance(sol)[101],
    age_at_z1 = age(sol)[101],
    age_today = sol.age_today,
)
```

Rebuild the solution whenever the cosmological parameters change.

## Next steps

- [Curved Cosmologies](tutorials/curvature.md) — open/closed geometry, `d_c` vs `d_M`, type dispatch, and closed-model edge cases.
- [Grids and Interpolation](tutorials/grids-and-interpolation.md) — skipping integrals, `DataInterpolations.jl`, and custom interpolators.
- [Quadrature and Autodiff](tutorials/quadrature-and-autodiff.md) — built-in and custom quadrature rules, optional Integrals.jl algorithms, the particle horizon, and automatic differentiation with `ForwardDiff`, `Mooncake`, and `Enzyme`.
- [Compiling with Reactant](tutorials/reactant.md) — tracing scalar and grid-only calls with `Reactant.jl`.
