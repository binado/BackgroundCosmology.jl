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
Supply `w0` to construct a wCDM model or both `w0` and `wa` for w₀wₐCDM. Models are flat
unless you give `Ωₖ`.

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

## Curvature

`Ωₖ > 0` gives an open model and `Ωₖ < 0` a closed one.

```@example basics
open_model = cosmology(; H₀ = 67.0, Ωₘ = 0.315, Ωₖ = 0.05)

(; radial_mpc = comoving_radial_distance(open_model, z),
   transverse_mpc = comoving_transverse_distance(open_model, z),
   curvature = Ωₖ(open_model))
```

The angular-diameter and luminosity distances, the distance modulus and the volume element
follow the transverse distance `d_M`; [`comoving_volume`](@ref) is the volume of the curved
ball of radius `d_c`.

The geometry is a type parameter: [`FlatLCDM`](@ref) is `LCDM{Flat}`, and a curved model is
`LCDM{Curved{T}}`. Code can therefore specialize on flat models, while the sign of `Ωₖ`
stays a runtime value. A named tuple with an `Ωₖ` key builds a curved model, even when the
value is zero.

In strongly closed, low-matter models `E(z)²` turns negative at some redshift, where
evaluations throw a `DomainError`. In closed models `d_M` is negative past the antipode,
where [`distmod`](@ref) throws.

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
using Integrals

hermite = solve(c, BackgroundSolver(; interpolator = CubicHermiteSpline); grid)
alg = BackgroundSolver(; integrator = Integrals.GaussLegendre(; n = 8), interpolator = LinearInterpolation)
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
evaluations and grid-only solutions (`interpolator =
nothing`), the latter through a package extension. A traced grid is not validated, so the
caller must pass a nonempty, finite, nonnegative, strictly increasing grid. Interpolated queries and redshifts off the stored grid are not
Reactant-compatible.

The integrator controls quadrature on each interval, and you can reuse the same algorithm
across models. Any Integrals.jl algorithm works, for example
`integrator = (QuadGKJL(), (; reltol = 1e-12))`. The age today is computed with
`age_integrator`, which must be an open rule (the default is a 64-node Gauss–Legendre rule).

## Distance and volume grids

If you only need values at known nodes, a grid-only solution needs no interpolation.

```@example basics
redshifts = range(0.0, 2.0; length = 101)
table = solve(c, BackgroundSolver(; lookback = false); grid = redshifts)
all_sky = 4π .* comoving_volume_element(table)  # Mpc³ per unit redshift
last(all_sky)
```

[`comoving_volume_element`](@ref) returns the volume per steradian, so multiply by `4π` for
the all-sky value.

`lookback = false` skips the lookback-time integral, so `lookback_time` and `age` throw an
`ArgumentError` on `table`. Similarly, `distance = false` skips the distance integral for a
solution that only needs times.

## Choosing a quadrature algorithm

Direct evaluations on a cosmology use fixed-order Gauss–Legendre rules, which support
ForwardDiff dual numbers. To choose the algorithm, solve with a [`BackgroundSolver`](@ref):

```@example basics
using Integrals
alg = BackgroundSolver(; integrator = Integrals.GaussLegendre(; n = 80))
luminosity_distance(solve(c, alg; grid = [2.0]))
```

Any [Integrals.jl](https://github.com/SciML/Integrals.jl) one-dimensional algorithm works. For
example, `integrator = (QuadGKJL(), (; reltol = 1e-12))` sets an explicit tolerance. To plug in
your own scheme, implement an `AbstractIntegralAlgorithm`.
