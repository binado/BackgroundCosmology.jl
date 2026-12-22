# Repository Guidelines

BackgroundCosmology.jl: FLRW background cosmology (ΛCDM, wCDM, w0waCDM; flat or curved) with a
[Cosmology.jl](https://github.com/JuliaAstro/Cosmology.jl)-style API and **no units by default**:
`H₀` in km/s/Mpc, distances in Mpc, times in Gyr.

- Layout: `src/model.jl` (curvature and model types, `cosmology` builders, `E`/`H`/`w`), `src/quadrature.jl`
  (`_integrate` over Integrals.jl algorithms), `src/distance.jl`, `src/time.jl`
  (`age`, `lookback_time`), `src/conversion.jl` (constants, from
  `DynamicQuantities.Constants`), `src/units.jl` (quantity methods), `src/solution.jl` (`solve`/`BackgroundSolver`/
  `CosmologySolution`: the two cumulative integrals tabulated on a grid; `E`, `w`, `1/E` stay
  exact; `BackgroundSolver(distance = false)` / `(lookback = false)` skip one, held as type
  parameters so `solve` stays type stable), `ext/BackgroundCosmologyDataInterpolationsExt.jl`, and
  `ext/BackgroundCosmologyReactantExt.jl` (skips `_check_grid` for `Reactant.TracedRArray{<:Any,1}`).
- DynamicQuantities is a hard dependency and units are first-class, selected by the type of `H₀`;
  plain numbers stay the default. `@us_str` is re-exported (not `@u_str`, which Unitful also
  exports). A DynamicQuantities `H₀` gives quantities in
  symbolic km/s/Mpc, Mpc, Mpc³ and Gyr. The hooks are `_hubble_distance`, `_hubble_time_gyr` and
  `_value` (the number behind a result; use it wherever a dimensionless value is needed, as in
  `distmod` and `_curvature_argument`). Do not add unit-first methods. Volume elements carry no
  `sr`. The quantity constructors must annotate every positional argument as narrowly as the
  struct fields, or they are ambiguous with the default constructors.
- Geometry is the type parameter `AbstractCosmology{K <: AbstractCurvature}` (`Flat` or
  `Curved`, `public` but not exported); `FlatLCDM = LCDM{Flat}` etc. Dispatch on
  `AbstractCosmology{Flat}` / `AbstractCosmology{<:Curved}` for geometry and on
  `LCDM`/`WCDM`/`W0WaCDM` for dark energy. Keep `K` first and bounded in the structs. The
  sign of `Ωₖ` is a value: `_sinhc`/`_volume_factor` (`src/distance.jl`) pick series, sinh
  or sin with `ifelse` (never `if`, for Reactant), with safe dummy arguments in the unused
  branch so duals never see `0/0`.
- Interpolation is our own interface with no hard dependency: `BackgroundSolver(interpolator = m)`
  calls the public `interpolant(m, z, y, dydx)`, which returns a ForwardDiff-compatible callable.
  The default `interpolator = nothing` is grid-only (off-grid queries throw). The
  DataInterpolations extension defines `interpolant` for its constructor types
  (`CubicHermiteSpline`, `PCHIPInterpolation`, `CubicSpline`, `QuadraticSpline`,
  `LinearInterpolation`); never add methods to DataInterpolations' own functions. Range
  checks (`DomainError` outside `[0, last(grid)]`) stay in package code.
- Reactant: direct evaluations trace (opt-in suite in
  `test/reactant`). Grid-only `solve` traces via the Reactant extension (traced grids are not
  validated). Interpolated paths
  are not Reactant-compatible; do not claim more than the suite verifies.
- Default quadrature is fixed-order Gauss–Legendre (`Integrals.GaussLegendre` with nodes from
  FastGaussQuadrature, which stays a dependency), never adaptive, so ForwardDiff duals
  propagate through every call. Every integral goes through `_integrate(f, lo, hi, p, alg)`
  (`src/quadrature.jl`), which is `solve(IntegralProblem(...), alg)` (integrands are top-level
  `f(x, p)` functions with data passed as `p`, never closures) for any
  `AbstractIntegralAlgorithm` (or `(alg, kwargs)`). Plain methods (`f(c, z)`) take no algorithm and
  use the fixed defaults; a custom one is chosen only through `BackgroundSolver`. Keep new integrals that way and pin the defaults against adaptive `QuadGK` (a
  test-only dependency) in the tests. There is no fixed-rule fast path: each solve costs ~160 bytes.
- Build the problems with `IntegralFunction{false, FullSpecialize}`: the default `AutoSpecialize`
  costs ~4 µs and ~60 allocations per solve. Wrap the algorithm in `_finite` (an identity
  `ChangeOfVariables`): Integrals' default `transformation_if_inf` branches on `isinf`, which
  breaks Reactant tracing.
- `BackgroundSolver` carries `integrator` (the grid), `age_integrator` (the age today) and
  `interpolator`. `solve` is `CommonSolve.solve`, qualified.
- `comoving_volume_element` is per steradian; the all-sky `dV_c/dz` is `4π` times it.
- `cosmology(::Type, ::NamedTuple)` / `cosmology(::NamedTuple)` build from sampler
  hyperparameters and ignore extra keys; keep them.
- Format with Fatou (`just fmt`; CI runs `just fmt-check`).
- Test with `just test` (Julia 1.12; includes Aqua, and JET where available).
- Conventional Commits. Do not add dependencies on GWDistributions or any `GWBackground*`
  package, not even in the test target.
