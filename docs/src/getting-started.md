# Getting Started

```@meta
CurrentModule = BackgroundCosmology
```

## Installation

On Julia 1.12 or later, install directly from GitHub.

```julia
using Pkg
Pkg.add(url = "https://github.com/binado/BackgroundCosmology.jl")
```

## Models and observables

[`cosmology`](@ref) uses the default flat ΛCDM parameters with no arguments.
Supply `w0` to construct a flat wCDM model or both `w0` and `wa` for flat w₀wₐCDM.

```@example basics
using BackgroundCosmology

c = cosmology(; H0 = 67.0, Ωm = 0.315, w0 = -0.9, wa = 0.2)
z = 1.0

(; luminosity_distance_mpc = luminosity_distance(c, z),
   lookback_time_gyr = lookback_time(c, z))
```

You can also call `cosmology((H0 = 67.0, Ωm = 0.315))` with a named tuple.
Extra keys in the tuple are ignored, which lets you pass a sampler's full set of
hyperparameters.

## Distance and volume grids

```@example basics
redshifts = range(0.0, 2.0; length = 101)
grid = distance_and_volume_grid(c, redshifts)
last(grid.differential_comoving_volume)
```

Pass a nonempty, nonnegative, strictly increasing grid. The package assumes the
caller has validated it. [`distance_and_volume_grid`](@ref) returns all-sky
differential volume in Mpc³ per unit redshift. [`comoving_volume_element`](@ref)
returns the volume per steradian.

## Choosing a quadrature method

Integrating functions accept a `method` keyword. The default fixed-order
Gauss–Legendre rules support ForwardDiff dual numbers.

```@example basics
using BackgroundCosmology: GaussLegendreRule

luminosity_distance(c, 2.0; method = GaussLegendreRule(80))
```

Install and load Integrals.jl to use its one-dimensional algorithms. For example,
`method = (QuadGKJL(), (; reltol = 1e-12))` sets an explicit tolerance after
`using Integrals`. To implement a custom rule, extend [`integrate`](@ref).
