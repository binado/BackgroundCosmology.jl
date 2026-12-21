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

distances = luminosity_distance(sol)   # one value per grid node
ages = age(sol)                        # ages on the grid, in Gyr
(; distance_at_z1 = distances[101], age_at_z1 = ages[101], age_today = sol.age_today)
```

With a solution, omitting the redshift selects the stored grid; passing `sol.grid` is the
same. Each call returns a fresh array, so modifying it never changes the solution. The solution
keeps a reference to the grid you passed, so leave that unmodified. `E`, `w` and `hubble_parameter` evaluate the cosmology
exactly at any redshift.

The solution tabulates the integrals of `1/E(z)` and `1/((1+z) E(z))` from zero.
It computes today's age once with [`age`](@ref) (its own quadrature rule, not the solver's
`integrator`) and subtracts the lookback time to get the age at each redshift. Distances
and volumes use the same radial integral, so their algebraic relationships hold between
nodes.

Supply a nonempty, strictly increasing grid of finite, nonnegative redshifts;
otherwise [`solve`](@ref) throws an `ArgumentError` naming the offending node.

### Query between nodes

The default solution is grid-only: a redshift other than `sol.grid` throws an
`ArgumentError`. To query anywhere in `[0, last(grid)]`, choose an `interpolator`.
BackgroundCosmology has no hard dependency on an interpolation package. Loading
[DataInterpolations.jl](https://github.com/SciML/DataInterpolations.jl) activates an
extension that accepts its types; `CubicHermiteSpline` is recommended because it uses the
exact derivatives of both integrals at the nodes.

```@example basics
using DataInterpolations: CubicHermiteSpline, LinearInterpolation
using AbstractQuadratureRules: GaussLegendreRule

hermite = solve(c, BackgroundSolver(; interpolator = CubicHermiteSpline); grid)
alg = BackgroundSolver(; integrator = GaussLegendreRule(8), interpolator = LinearInterpolation)
linear = solve(c, alg; grid)
zq = 1.235
(; direct = luminosity_distance(c, zq),
   hermite = luminosity_distance(hermite, zq),
   linear = luminosity_distance(linear, zq),
   times = lookback_time(hermite, [0.31, 1.235, 2.0]),
   age_at_zq = age(hermite, zq))
```

Only the two cumulative integrals are interpolated. The integrals vanish at zero even if the
first node is positive: the origin is prepended to the table handed to the interpolant.
Queries (a scalar, any element of a vector, or `NaN`) outside `[0, last(grid)]` raise a
`DomainError`. Grid spacing controls the interpolation error, so check off-grid accuracy
against a direct evaluation.

The extension also supports `PCHIPInterpolation` (monotone, local), `CubicSpline`
(smooth) and `QuadraticSpline`, which ignore the derivatives; `PCHIPInterpolation` and
`CubicSpline` need at least three nodes, counting the prepended origin. They are less
accurate than Hermite in a gap between `z = 0` and a positive first node, where the exact
slope at the origin is lost. To use another package or your own scheme, add a method to
[`BackgroundCosmology.interpolant`](@ref) for your type.

[Reactant.jl](https://github.com/EnzymeAD/Reactant.jl) compilation is supported for direct
evaluations, [`distance_and_volume_grid`](@ref) and grid-only solutions (`interpolator =
nothing`), the latter through a package extension. A traced grid is not validated, so the
caller must pass a nonempty, finite, nonnegative, strictly increasing grid. Interpolated queries and redshifts off the stored grid are not
Reactant-compatible.

The integrator controls quadrature on each interval, and you can reuse the same algorithm
across models. After loading Integrals.jl, you can also supply
`integrator = (QuadGKJL(), (; reltol = 1e-12))`.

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
using AbstractQuadratureRules: GaussLegendreRule

luminosity_distance(c, 2.0; method = GaussLegendreRule(80))
```

Install and load Integrals.jl to use its one-dimensional algorithms. For example,
`method = (QuadGKJL(), (; reltol = 1e-12))` sets an explicit tolerance after
`using Integrals`. Rules come from [AbstractQuadratureRules.jl](https://github.com/binado/AbstractQuadratureRules.jl):
to implement a custom fixed rule, subtype `AbstractQuadratureRule` and implement `nodes_weights`;
for anything else, extend [`integrate`](@ref).
