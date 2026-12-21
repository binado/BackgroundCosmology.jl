# Repository Guidelines

BackgroundCosmology.jl: flat FLRW background cosmology (ΛCDM, wCDM, w0waCDM) with a
[Cosmology.jl](https://github.com/JuliaAstro/Cosmology.jl)-style API and **no units**:
`H₀` in km/s/Mpc, distances in Mpc, times in Gyr.

- Layout: `src/model.jl` (types, `cosmology` builders, `E`/`H`/`w`), `src/quadrature.jl`
  (`integrate` kernel over rules from AbstractQuadratureRules.jl), `src/distance.jl`, `src/time.jl`
  (`age`, `lookback_time`), `src/conversion.jl`, `src/solution.jl` (`solve`/`BackgroundSolver`/
  `CosmologySolution`: the two cumulative integrals tabulated on a grid; `E`, `w`, `1/E` stay
  exact), `ext/BackgroundCosmologyDataInterpolationsExt.jl`, and
  `ext/BackgroundCosmologyReactantExt.jl` (skips `_check_grid` for `Reactant.TracedRArray{<:Any,1}`).
- Interpolation is our own interface with no hard dependency: `BackgroundSolver(interpolator = m)`
  calls the public `interpolant(m, z, y, dydx)`, which returns a ForwardDiff-compatible callable.
  The default `interpolator = nothing` is grid-only (off-grid queries throw). The
  DataInterpolations extension defines `interpolant` for its constructor types
  (`CubicHermiteSpline`, `PCHIPInterpolation`, `CubicSpline`, `QuadraticSpline`,
  `LinearInterpolation`); never add methods to DataInterpolations' own functions. Range
  checks (`DomainError` outside `[0, last(grid)]`) stay in package code.
- Reactant: direct evaluations and `distance_and_volume_grid(c, z)` trace (opt-in suite in
  `test/reactant`). Grid-only `solve` traces via the Reactant extension (traced grids are not
  validated). Interpolated paths
  are not Reactant-compatible; do not claim more than the suite verifies.
- Fixed rules (`GaussLegendreRule`, `AbstractQuadratureRule`, `nodes_weights`) come from
  AbstractQuadratureRules.jl, an unregistered package pinned through `[sources]` in every
  `Project.toml` (root, `docs`, `test/reactant`); it requires Julia 1.12, hence our floor.
  `GaussLegendreRule(n)` needs FastGaussQuadrature loaded, so it stays a dependency.
- Default quadrature is fixed-order Gauss–Legendre, never adaptive, so ForwardDiff duals
  propagate through every call. Every integral goes through the dispatchable
  `integrate(f, lo, hi, method)` (`src/quadrature.jl`) and the integrating functions take a
  `method` keyword; keep new integrals that way and pin the defaults against adaptive
  `QuadGK` (a test-only dependency) in the tests.
- `ext/BackgroundCosmologyIntegralsExt.jl` adds Integrals.jl algorithms as `method`s. Build
  its problems with `IntegralFunction{false, FullSpecialize}`: the default `AutoSpecialize`
  costs ~4 µs and ~60 allocations per solve.
- `distance_and_volume_grid` returns the **all-sky** volume (`4π × comoving_volume_element`)
  for parity with the Python `astrogwb` stack; `comoving_volume_element` is per steradian.
- `cosmology(::Type, ::NamedTuple)` / `cosmology(::NamedTuple)` build from sampler
  hyperparameters and ignore extra keys; keep them.
- Format with Runic (`just install-runic` once, then `just fmt`; CI runs `just fmt-check`).
- Test with `just test` (Julia 1.12; includes Aqua, and JET where available).
- Conventional Commits. Do not add dependencies on GWDistributions or any `GWBackground*`
  package, not even in the test target.
