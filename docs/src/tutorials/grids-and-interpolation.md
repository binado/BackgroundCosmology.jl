# Grids and Interpolation

```@meta
CurrentModule = BackgroundCosmology
```

For repeated queries at the same cosmological parameters, use [`solve`](@ref) to tabulate
the two dimensionless cumulative integrals once on a redshift grid:

- Distance integral: ``\int_0^z \frac{dz'}{E(z')}``
- Lookback integral: ``\int_0^z \frac{dz'}{(1 + z') E(z')}``

By default, [`BackgroundSolver`](@ref) integrates both quantities on each grid interval
with a fixed 4-node Gauss–Legendre rule and computes `age_today` once using
`alg.age_integrator` (a 64-node Gauss–Legendre rule by default; see
[Quadrature and Autodiff](quadrature-and-autodiff.md)).

## Grid-only solutions

Without an interpolation package, `solve` produces a grid-only [`CosmologySolution`](@ref):

```@example grids
using BackgroundCosmology

c = cosmology(; H₀ = 67.0, Ωₘ = 0.315, w0 = -0.9, wa = 0.2)
z = range(0.0, 2.0; length = 201)
sol = solve(c; grid = z)

(;
    d_L_last = last(luminosity_distance(sol)),
    age_today = sol.age_today,
    age_at_z1 = age(sol)[101],
    exact_E = E(sol, 1.234),
)
```

Key behaviors:

- Calling an observable without a redshift (or with `sol.grid`) returns the stored values
  in a fresh array, so mutating the result never changes `sol`.
- The solution keeps a reference to `grid`, so leave the grid unmodified after calling
  `solve`.
- `grid` must be nonempty, finite, nonnegative, and strictly increasing; otherwise `solve`
  throws an `ArgumentError` naming the offending node.
- [`E`](@ref), [`w`](@ref), and [`hubble_parameter`](@ref) evaluate the underlying
  cosmology directly at any redshift, even on a grid-only solution.
- Passing any redshift other than `sol.grid` to an integral observable throws an
  `ArgumentError` on a grid-only solution.

## Skipping unused integrals and all-sky volume

If you only need distances/volumes or only need cosmic times, disable the other integral to
avoid computing it:

```@example grids
dist_only = solve(c, BackgroundSolver(; lookback = false); grid = z)
time_only = solve(c, BackgroundSolver(; distance = false); grid = z)

# comoving_volume_element is per steradian; multiply by 4π for all-sky dV_c/dz
all_sky_dV_dz = 4π .* comoving_volume_element(dist_only)
(; last_all_sky = last(all_sky_dV_dz), last_lookback = last(lookback_time(time_only)))
```

[`comoving_volume_element`](@ref) returns `dV_c / dz / dΩ` in Mpc³ sr⁻¹. Redshift-population
codes such as [GWDistributions.jl](https://github.com/binado/GWDistributions.jl) expect the
all-sky `dV_c/dz` (Mpc³ per unit redshift), which is `4π .* comoving_volume_element(sol)`.

Querying a skipped quantity throws an `ArgumentError`. [`E`](@ref), [`w`](@ref),
[`hubble_parameter`](@ref), and `sol.age_today` remain available.

## Querying between nodes with DataInterpolations.jl

BackgroundCosmology has no hard dependency on an interpolation library. Loading
[DataInterpolations.jl](https://github.com/SciML/DataInterpolations.jl) activates an
extension supporting:

- `CubicHermiteSpline` (recommended: uses the exact derivatives `1/E` and `1/((1+z) E)`)
- `PCHIPInterpolation` (monotone, local)
- `CubicSpline` (smooth)
- `QuadraticSpline`
- `LinearInterpolation`

```@example grids
using DataInterpolations: CubicHermiteSpline, CubicSpline, LinearInterpolation,
    PCHIPInterpolation, QuadraticSpline

zq = 1.235
exact = luminosity_distance(c, zq)
methods = (
    ("CubicHermiteSpline", CubicHermiteSpline),
    ("PCHIPInterpolation", PCHIPInterpolation),
    ("CubicSpline", CubicSpline),
    ("QuadraticSpline", QuadraticSpline),
    ("LinearInterpolation", LinearInterpolation),
)

map(methods) do (name, interp)
    s = solve(c, BackgroundSolver(; interpolator = interp); grid = z)
    est = luminosity_distance(s, zq)
    (; method = name, rel_err = abs(est - exact) / exact)
end
```

Vector queries work the same way:

```@example grids
hermite = solve(c, BackgroundSolver(; interpolator = CubicHermiteSpline); grid = z)
(;
    lookback = lookback_time(hermite, [0.25, 1.235]),
    age_today = age(hermite, 0.0),
)
```

### Domain, origin prepending, and node counts

Only the two cumulative integrals are interpolated, on `[0, last(grid)]`. Queries outside
that interval (or `NaN`) throw a `DomainError`. Because distances and volumes share the
same radial integral, their algebraic identities remain consistent between nodes.

Both integrals vanish at `z = 0` with slope `1/E(0) = 1`. If `first(grid) > 0`, the origin
`(z = 0, y = 0, dydx = 1)` is prepended to the table handed to the interpolant:

- `CubicHermiteSpline` keeps the exact slope `1` at the origin, staying accurate across the
  gap `[0, first(grid)]`.
- The other four schemes ignore `dydx`, so they are less accurate if `first(grid)` is far
  above zero.
- `PCHIPInterpolation` and `CubicSpline` require at least three nodes (counting the
  prepended origin).

Grid spacing sets the interpolation error; check off-grid values against direct evaluation
when choosing a grid.

## Custom interpolators

To plug in another interpolation package or your own scheme, define a method for
[`BackgroundCosmology.interpolant`](@ref):

```@example grids
struct MyLinear end

struct MyLinearTable{Z, Y}
    z::Z
    y::Y
end

function (itp::MyLinearTable)(x)
    i = clamp(searchsortedlast(itp.z, x), 1, length(itp.z) - 1)
    t = (x - itp.z[i]) / (itp.z[i + 1] - itp.z[i])
    return (1 - t) * itp.y[i] + t * itp.y[i + 1]
end

BackgroundCosmology.interpolant(::MyLinear, z, y, dydx) = MyLinearTable(z, y)

custom = solve(c, BackgroundSolver(; interpolator = MyLinear()); grid = z)
(;
    custom_dL = luminosity_distance(custom, 1.235),
    direct_dL = luminosity_distance(c, 1.235),
)
```

The `interpolant(method, z, y, dydx)` contract:

- `z` is strictly increasing, starts at `z = 0`, and has at least two entries.
- `y` holds the cumulative integral values and `dydx` its exact derivatives (`1/E` for
  distance, `1/((1 + z) E)` for lookback). Slope-free schemes may ignore `dydx`.
- Return a callable `itp(z)`. Queries are range-checked to `[0, last(z)]` by the solution,
  so `itp` does not need to extrapolate.
- To propagate `ForwardDiff` dual numbers through gradients, `itp` must accept and return
  dual numbers in `z`, `y`, and `dydx`.
