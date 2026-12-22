# BackgroundCosmology.jl

[![CI](https://github.com/binado/BackgroundCosmology.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/binado/BackgroundCosmology.jl/actions/workflows/CI.yml)

FLRW background cosmology for gravitational-wave population work, with a
[Cosmology.jl](https://github.com/JuliaAstro/Cosmology.jl)-style API and **no units**:
`H₀` is in km/s/Mpc, distances in Mpc, times in Gyr. Supports ΛCDM, wCDM and w0waCDM, flat or
with curvature `Ωₖ` of either sign (no radiation). `hubble_constant_si` and cosmic times convert with the LAL
megaparsec (`LAL_PC_SI * 1e6`), the same value as astrogwb's `MPC_IN_METERS`. Comoving
distances are `c / H₀` in Mpc, so that conversion cancels.

By default all integrals use fixed-order Gauss–Legendre rules ([Integrals.jl](https://github.com/SciML/Integrals.jl)'s
`GaussLegendre`, nodes from FastGaussQuadrature), never adaptive quadrature, so [ForwardDiff](https://github.com/JuliaDiff/ForwardDiff.jl) duals
propagate through the calculation. See [Choosing the quadrature algorithm](#choosing-the-quadrature-algorithm)
for alternatives.

## Installation

```julia
using Pkg
Pkg.add(url = "https://github.com/binado/BackgroundCosmology.jl")
```

## Example

```julia
using BackgroundCosmology

c = cosmology(; H₀ = 67.0, Ωₘ = 0.315)             # FlatLCDM; Planck 2018 if no keywords
c = cosmology(; H₀ = 67.0, Ωₘ = 0.315, w0 = -0.9)  # FlatWCDM
c = cosmology(; H₀ = 67.0, Ωₘ = 0.315, w0 = -0.9, wa = 0.2)  # FlatW0WaCDM

E(c, 1.0)                        # H(z) / H₀
luminosity_distance(c, 1.0)          # Mpc
comoving_radial_distance(c, 1.0)     # Mpc
comoving_volume_element(c, 1.0)  # Mpc³ per steradian per unit redshift
age(c), lookback_time(c, 1.0)    # Gyr
```

## Curvature

Pass `Ωₖ` (positive: open, negative: closed) to get a curved model:

```julia
c = cosmology(; H₀ = 67.0, Ωₘ = 0.315, Ωₖ = -0.01)           # LCDM
c = cosmology(; H₀ = 67.0, Ωₘ = 0.315, Ωₖ = 0.01, w0 = -0.9)  # WCDM
comoving_radial_distance(c, 1.0)      # d_c, along the line of sight
comoving_transverse_distance(c, 1.0)  # d_M, which d_A, d_L and the volumes build on
Ωₖ(c)
```

The geometry is the type parameter of [`AbstractCosmology`](https://binado.github.io/BackgroundCosmology.jl/dev/api):
`LCDM{Flat}` (alias `FlatLCDM`) or `LCDM{Curved{T}}`, and likewise for `WCDM` and
`W0WaCDM`, so methods can dispatch on `AbstractCosmology{BackgroundCosmology.Flat}`. The
sign of `Ωₖ` is a value, so a sampler can cross zero without changing type.

Two things are not validated. Strongly closed, low-matter models (e.g. `Ωₘ = 0.05`,
`Ωₖ = -0.3`) have `E² < 0` at some redshift (a bounce, no Big Bang) and throw a
`DomainError` there (`NaN` under Reactant). In closed models `d_M` decreases beyond the
equator and is negative past the antipode, where `distmod` throws.

## Repeated queries

Use the CommonSolve interface to tabulate distances and cosmic times once per
cosmology. Pass the solution to the same observables you use for direct quadrature.

```julia
z = range(0.0, 2.0; length = 201)
sol = solve(c; grid = z)             # grid-only: no interpolation package needed

luminosity_distance(sol)             # on the grid (same as luminosity_distance(sol, sol.grid))
age(sol)                             # ages on the grid; sol.age_today is the age today

using DataInterpolations             # activates the interpolation extension
sol = solve(c, BackgroundSolver(; interpolator = CubicHermiteSpline); grid = z)
luminosity_distance(sol, 1.235)      # scalar query, interpolated
lookback_time(sol, [0.25, 1.235])    # vector query
age(sol, 0.0)                        # today

using Integrals
alg = BackgroundSolver(; integrator = Integrals.GaussLegendre(; n = 8), interpolator = LinearInterpolation)
sol = solve(c, alg; grid = z)
```

The solver integrates `1/E` and `1/((1+z) E)` with four Gauss–Legendre nodes per
interval and stores both cumulative integrals on the grid. Supply a nonempty, finite,
nonnegative, strictly increasing grid (otherwise an `ArgumentError` is thrown); the
solution keeps a reference to it, so leave it unmodified. Observables called without a redshift or with `sol.grid` return the stored values
in fresh arrays. `E`, `w` and `hubble_parameter` are exact at any redshift, and the age
today is computed once with `alg.age_integrator` (a 64-node Gauss–Legendre
rule by default; not the solver's `integrator`). The age integrand has a removable `0·∞`
at its lower endpoint, so `age_integrator` must be an open rule such as Gauss–Legendre or
Gauss–Kronrod.

Other redshifts need an `interpolator`; with the default `interpolator = nothing` they
throw an `ArgumentError`. The package has no hard dependency on an interpolation library:
`interpolator` is passed to `BackgroundCosmology.interpolant(interpolator, z, y, dydx)`,
which must return a callable `itp(z)`. Loading
[DataInterpolations.jl](https://github.com/SciML/DataInterpolations.jl) adds methods for
`CubicHermiteSpline` (recommended: it uses the exact derivatives `1/E` and `1/((1+z) E)`),
`PCHIPInterpolation`, `CubicSpline`, `QuadraticSpline` and `LinearInterpolation`. To use
another package or your own scheme, add a method for your type:

```julia
BackgroundCosmology.interpolant(::MyScheme, z, y, dydx) = MyInterpolant(z, y, dydx)
```

Only the two integrals are interpolated, on `[0, last(grid)]` (with the origin prepended if
the grid starts above zero); queries outside it throw a `DomainError`. Check accuracy
between nodes against direct quadrature when choosing the grid spacing.

If you only need one of the two integrals, skip the other:

```julia
sol = solve(c, BackgroundSolver(; lookback = false); grid = z)  # distances and volumes only
sol = solve(c, BackgroundSolver(; distance = false); grid = z)  # times only
```

Querying a skipped quantity throws an `ArgumentError`. `E`, `w` and `hubble_parameter`
are always available.

`comoving_volume_element` is per steradian. Redshift-population codes such as
[GWDistributions.jl](https://github.com/binado/GWDistributions.jl) expect the **all-sky**
`dV_c/dz` (Mpc³ per unit redshift), which is `4π .* comoving_volume_element(sol)`.

For sampler hyperparameters, build from a `NamedTuple` (extra keys are ignored; an `Ωₖ`
key selects the curved model):

```julia
cosmology((H₀ = 67.0, Ωₘ = 0.315, Ξ₀ = 1.2))   # FlatLCDM(67.0, 0.315)
cosmology((H₀ = 67.0, Ωₘ = 0.315, Ωₖ = 0.0))   # LCDM(67.0, 0.315, 0.0), curved type
FlatLCDM((H₀ = 67.0, Ωₘ = 0.315, Ωₖ = 0.1))    # FlatLCDM(67.0, 0.315): `Ωₖ` ignored
```

## Development

```
just install-runic   # once
just fmt             # format with Runic
just test            # Pkg.test() on Julia 1.12
just test-reactant   # opt-in Reactant CPU tests (installs a separate environment)
```

### Build the documentation

From the repository root, use Julia 1.12 to build the site and run the examples.

```sh
julia --project=docs -e 'using Pkg; Pkg.instantiate()'
julia --project=docs docs/make.jl
```

Serve `docs/build/1` as the root of a local static site to preview the result.

The Documentation workflow checks the build on pull requests. A push to `main`
or a version tag matching `v*` can publish the site. You can also run the workflow
manually on `main`. DocumenterVitepress uses the built-in `GITHUB_TOKEN` to update
the versioned `gh-pages` branch. The same workflow uploads that entire site tree
and deploys it to GitHub Pages.

Set **Settings → Pages → Build and deployment → Source** to **GitHub Actions**.
If the `github-pages` environment restricts deployments, allow the `main` branch
and the `v*` tag pattern. The site serves development docs at `/dev/` and, after
the first release build, release docs at `/stable/` and the versioned paths
under [the project site](https://binado.github.io/BackgroundCosmology.jl/).

GitHub suppresses workflow triggers for tags created using another workflow's
built-in token. If TagBot creates a tag that way, run the Documentation workflow
manually on that tag to publish its docs.

## Choosing the quadrature algorithm

Direct calculations on a cosmology (`luminosity_distance(c, z)`, `age(c, z)`, …) use fixed
rules. To choose the algorithm, pass a `BackgroundSolver` to `solve`: `integrator` computes
both cumulative integrals on each grid interval and `age_integrator` the age today. Each is
an [Integrals.jl](https://github.com/SciML/Integrals.jl) algorithm (any
`SciMLBase.AbstractIntegralAlgorithm`), solved as a one-dimensional `IntegralProblem`.

```julia
using BackgroundCosmology
using Integrals

c = FlatLCDM(67.0, 0.315)
alg = BackgroundSolver(; integrator = (QuadGKJL(), (; reltol = 1e-12)),  # with tolerances
                         age_integrator = Integrals.GaussLegendre(; n = 100))
sol = solve(c, alg; grid = [2.0])
luminosity_distance(sol)
```

To plug in your own scheme, implement an `AbstractIntegralAlgorithm` for Integrals.jl.

The defaults are fixed rules (40 nodes for `d_c`, 64 for `age`, 4 per interval on a grid)
that are accurate to ~1e-12. Adaptive algorithms from Integrals.jl use their own, looser
default tolerances, so pass `reltol` if you need parity. Every integral is a
`solve(IntegralProblem(...), alg)`, so the fixed rules pay a small constant overhead per
call (about 160 bytes) compared with a hand-rolled loop.

## Reactant compilation

The built-in fixed Gauss–Legendre path supports [Reactant.jl](https://github.com/EnzymeAD/Reactant.jl)
compilation with traced cosmology parameters, scalar redshift and redshift arrays. Reactant
is optional and is not a package dependency.

```julia
using Reactant, BackgroundCosmology

c = Reactant.to_rarray(cosmology(); track_numbers = true)
z = Reactant.to_rarray(0.5; track_numbers = true)
f = @compile luminosity_distance(c, z)
f(c, z)

# Validate the grid in the caller before transferring it to Reactant.
z_grid = Reactant.to_rarray(collect(range(0.0, 2.0; length = 101)))
function distances(c, z)
    sol = solve(c; grid = z)
    return luminosity_distance(sol)
end
g = @compile distances(c, z_grid)
g(c, z_grid)
```

Use `track_numbers = true` to make scalar inputs, including fields inside a cosmology,
vary at runtime. Plain Julia scalars become compile-time constants. Compiled functions
can be reused with inputs of matching types and shapes; prefer Reactant arrays for large
grids so interval integration and the cumulative sum compile as array operations.
Prefix sums may reassociate additions, so grid results agree to floating-point rounding
rather than bit for bit.

Grid-only solutions (`solve(c; grid = z)` with the default `interpolator = nothing`) also
trace, through `BackgroundCosmologyReactantExt`. While tracing, the grid cannot be
inspected on the host, so it is not validated (nonempty, finite, nonnegative, strictly
increasing): you are responsible for passing a valid grid. Host arrays and ranges are still
validated. Interpolated queries (any
redshift off the stored grid, or an `interpolator`) are not Reactant-compatible.

Verified with Julia 1.12.5 and Reactant 0.2.318 on CPU with Float64 calculations.
The opt-in test suite covers all three dark-energy models, flat and curved,
`E`, `hubble_parameter`, the distance and volume functions, `age`, `lookback_time` and
grid-only solutions. Adaptive/custom integration algorithms (any non-default Integrals.jl algorithm) and `hubble_constant_si`
(which explicitly converts to a host `Float64`) are outside this tracing guarantee.
