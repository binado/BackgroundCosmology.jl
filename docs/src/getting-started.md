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

c = cosmology(; H₀ = 67.0, Ωₘ = 0.315, w0 = -0.9, wa = 0.2)
z = 1.0

(; luminosity_distance_mpc = luminosity_distance(c, z),
   lookback_time_gyr = lookback_time(c, z))
```

You can also call `cosmology((H₀ = 67.0, Ωₘ = 0.315))` with a named tuple.
Extra keys in the tuple are ignored, which lets you pass a sampler's full set of
hyperparameters.

## Solve once for repeated queries

For many queries at the same cosmological parameters, use [`solve`](@ref).
Choose a grid that covers the redshifts you need. Rebuild the solution when
the cosmological parameters change.

```@example basics
grid = range(0.0, 4.0; length = 401)
sol = solve(c; grid)

distances = luminosity_distance(sol)             # one value per grid node
times = lookback_time(sol, [0.31, 1.235, 2.0])   # arbitrary query order
(; distance_at_z1 = distances[101], times, age_at_z1 = age(sol, 1.0))
```

With a solution, omitting the redshift selects the original grid. In particular,
`age(sol)` returns a vector and `age(sol, 0)` returns the age today. Passing the
stored grid (`sol.grid`) also skips interpolation. The solution keeps its own copy of the grid.

The solution tabulates the integrals of `1/E(z)` and `1/((1+z) E(z))` from zero.
It computes today's age once with [`age`](@ref) and subtracts the lookback time
to get the age at each redshift. Distances and volumes use the same radial
integral, so their algebraic relationships hold between nodes.

Supply a nonempty, strictly increasing grid of finite, nonnegative redshifts;
otherwise [`solve`](@ref) throws an `ArgumentError` naming the offending node. The
integrals vanish at zero even if the first node is positive: the origin is
prepended explicitly to the table handed to the interpolator. Queries
(a scalar, any element of a vector, or `NaN`) outside `[0, last(grid)]` raise a `DomainError`.

### Choose an algorithm

[`BackgroundSolver`](@ref) defaults to four Gauss–Legendre nodes per interval
and a cubic Hermite spline from [DataInterpolations.jl](https://github.com/SciML/DataInterpolations.jl)
built from the exact derivatives of each integral. The
integrator controls quadrature on each interval. Grid spacing also controls
interpolation error, so check off-grid accuracy against a direct evaluation.

```@example basics
using BackgroundCosmology: GaussLegendreRule
import DataInterpolations

alg = BackgroundSolver(; integrator = GaussLegendreRule(8),
                         interpolator = (z, y, dydx) -> DataInterpolations.LinearInterpolation(y, z))
linear = solve(c, alg; grid)
zq = 1.235
(; direct = luminosity_distance(c, zq),
   hermite = luminosity_distance(sol, zq),
   linear = luminosity_distance(linear, zq))
```

You can reuse the same algorithm across models. After loading Integrals.jl,
you can also supply `integrator = (QuadGKJL(), (; reltol = 1e-12))`.

The `interpolator` is a function `(z, y, dydx) -> itp` that returns a callable `itp(z)`
from the nodes, tabulated values and exact derivatives (`1/E` and `1/((1+z)E)`).
The default is [`BackgroundCosmology.hermite_interpolator`](@ref). Slope-free
alternatives ignore `dydx`, for example
`(z, y, _) -> DataInterpolations.PCHIPInterpolation(y, z)` (monotone, local),
`(z, y, _) -> DataInterpolations.CubicSpline(y, z)` (smooth, needs three nodes) or
`LinearInterpolation(y, z)`. They are less accurate than Hermite in a gap between
`z = 0` and a positive first node, where the exact slope at the origin is lost.
Interpolants are only evaluated on `[0, last(grid)]`.

## Distance and volume grids

If you only need distances and all-sky differential volumes at known nodes,
[`distance_and_volume_grid`](@ref) skips the time integral and interpolation.

```@example basics
redshifts = range(0.0, 2.0; length = 101)
table = distance_and_volume_grid(c, redshifts)
last(table.differential_comoving_volume)
```

Pass a nonempty, nonnegative, strictly increasing grid. The package assumes the
caller has validated it. [`distance_and_volume_grid`](@ref) returns all-sky
differential volume in Mpc³ per unit redshift. [`comoving_volume_element`](@ref)
returns the volume per steradian.

## Choosing a quadrature method

Direct evaluations on a cosmology accept a `method` keyword. The default fixed-order
Gauss–Legendre rules support ForwardDiff dual numbers.

```@example basics
using BackgroundCosmology: GaussLegendreRule

luminosity_distance(c, 2.0; method = GaussLegendreRule(80))
```

Install and load Integrals.jl to use its one-dimensional algorithms. For example,
`method = (QuadGKJL(), (; reltol = 1e-12))` sets an explicit tolerance after
`using Integrals`. To implement a custom rule, extend [`integrate`](@ref).
