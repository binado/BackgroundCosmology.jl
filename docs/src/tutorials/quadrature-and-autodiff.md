# Quadrature and Automatic Differentiation

```@meta
CurrentModule = Hubble
```

Hubble provides fixed quadrature rules and optionally supports [Integrals.jl](https://github.com/SciML/Integrals.jl).

## Built-in defaults

Direct calls on a cosmology (`luminosity_distance(c, z)`, `age(c, z)`, …) and the default
[`BackgroundSolver`](@ref) use fixed-order Gauss–Legendre rules (nodes from
FastGaussQuadrature.jl) with no adaptive branching:

- Direct radial distances: 40 nodes in ``u = 1 - 1/\sqrt{1+z}``
- Ages (`age` and `sol.age_today`): 64 nodes in ``\sqrt{a}``
- Grid intervals in `solve`: 4 nodes per interval

The direct distance and age rules reach roughly `1e-12` relative accuracy across standard
models. The accuracy of a grid solution depends on the grid spacing: for flat ΛCDM up to
`z = 10`, the relative distance error is about `1e-14` at a spacing of 0.1, `1e-9` at 0.5 and
`4e-7` at 1. Use a finer grid or a higher-order `integrator` for coarse grids. The fixed
rules allow `ForwardDiff` duals, Mooncake and Enzyme reverse-mode AD, and
[Reactant](reactant.md) tracing to pass through without branching.

## Choosing the quadrature algorithm

Use `BackgroundSolver(integrator = Hubble.GaussLegendreRule(8))` for eight nodes per interval.
You can also supply `Hubble.GaussLegendreRule(nodes, weights)`, or any other
`AbstractQuadratureRule` from
[AbstractQuadratureRules.jl](https://github.com/binado/AbstractQuadratureRules.jl) with
`LebesgueMeasure()`. Weighted rules, such as Gauss–Chebyshev, throw a `MethodError`. The
nodes must lie on `[-1, 1]` and the weights sum to 2; this is not checked.

After loading Integrals.jl, pass any `SciMLBase.AbstractIntegralAlgorithm` to [`BackgroundSolver`](@ref) via
`integrator` (used on each grid interval) and `age_integrator` (used once for `age_today`).
To supply solver keywords such as tolerances, pass an `(algorithm, kwargs::NamedTuple)`
tuple:

```@example quadrature
using Hubble
using Integrals

c = FlatLCDM(67.0, 0.315)
direct = comoving_radial_distance(c, 2.0)

gl80 = BackgroundSolver(; integrator = Integrals.GaussLegendre(; n = 80))
comp = BackgroundSolver(; integrator = Integrals.GaussLegendre(; n = 20, subintervals = 8))
gk = BackgroundSolver(;
    integrator = (QuadGKJL(), (; reltol = 1.0e-12)),
    age_integrator = Integrals.GaussLegendre(; n = 100),
)

(;
    direct,
    gl80 = only(comoving_radial_distance(solve(c, gl80; grid = [2.0]))),
    composite = only(comoving_radial_distance(solve(c, comp; grid = [2.0]))),
    quadgk = only(comoving_radial_distance(solve(c, gk; grid = [2.0]))),
)
```

Adaptive algorithms from Integrals.jl use their own, looser default tolerances, so pass an
explicit `reltol` if you need parity with the built-in fixed rules.

Because the age integrand has a removable `0·∞` at its lower endpoint, `age_integrator`
must be an open rule (such as Gauss–Legendre or Gauss–Kronrod). To plug in your own
quadrature scheme, extend `Hubble.integrate(f, lo, hi, p, rule)` for your rule type. The default
`Hubble.integrate_cumulative` calls it with a vector-valued integrand. You can also
specialize `Hubble.integrate_cumulative(f, lo, hi, p, rule)` for arrays of interval bounds.

## High redshift and the particle horizon

Because direct radial distances integrate in ``u = 1 - 1/\sqrt{1+z'}``, the high-redshift
tail is compressed and `z = Inf` evaluates the particle horizon:

```@example quadrature
(;
    z_1000 = comoving_radial_distance(c, 1000.0),
    z_10000 = comoving_radial_distance(c, 1.0e4),
    horizon = comoving_radial_distance(c, Inf),
)
```

Without matter (`Ωₘ = 0`), the particle horizon is infinite; this is not detected, so the
value returned at `z = Inf` is meaningless in that case.

## Automatic differentiation with ForwardDiff

Because the default quadrature rules and curvature series are branch-free,
[ForwardDiff.jl](https://github.com/JuliaDiff/ForwardDiff.jl) dual numbers propagate
through direct observables, grid solutions, and interpolated queries (provided the
interpolator accepts dual numbers, as `CubicHermiteSpline` does):

```@example autodiff
using Hubble
using DataInterpolations: CubicHermiteSpline
using ForwardDiff

# Direct evaluation: FlatW0WaCDM
θ_flat = [67.0, 0.315, -0.9, 0.2]
build_flat(θ) = FlatW0WaCDM(θ[1], θ[2], θ[3], θ[4])

g_dL = ForwardDiff.gradient(θ -> luminosity_distance(build_flat(θ), 1.5), θ_flat)
g_age = ForwardDiff.gradient(θ -> age(build_flat(θ), 0.5), θ_flat)

# Grid solution and CubicHermiteSpline interpolation
grid = range(0.0, 2.0; length = 201)
alg = BackgroundSolver(; interpolator = CubicHermiteSpline)
g_sol = ForwardDiff.gradient(θ -> luminosity_distance(solve(build_flat(θ), alg; grid), 1.5), θ_flat)

# Curved LCDM, including ∂/∂Ωₖ
θ_curved = [67.0, 0.315, -0.01]
g_curved = ForwardDiff.gradient(
    θ -> luminosity_distance(LCDM(θ[1], θ[2], θ[3]), 1.5),
    θ_curved,
)

(; g_dL, g_sol, max_diff = maximum(abs.(g_dL .- g_sol)), g_age, g_curved)
```

You can also differentiate with respect to redshift `z` directly, e.g.
`ForwardDiff.derivative(z -> luminosity_distance(c, z), 1.0)`.

## Automatic differentiation with Mooncake

The same default rules differentiate under [Mooncake.jl](https://github.com/chalk-lab/Mooncake.jl),
for example through [DifferentiationInterface.jl](https://github.com/JuliaDiff/DifferentiationInterface.jl):

```julia
import DifferentiationInterface as DI
using Mooncake # activates the DifferentiationInterface extension

backend = DI.AutoMooncake()
g = DI.gradient(θ -> luminosity_distance(build_flat(θ), 1.5), backend, θ_flat)
```

Direct observables, grid solutions, interpolated queries, and `redshift_at_lookback_time`
all support Mooncake reverse-mode gradients; the opt-in test suite (`just test-ad`, in
`test/ad`) checks them against ForwardDiff. Forward-mode Mooncake (`DI.AutoMooncakeForward()`)
works as well.

Mooncake cannot differentiate through the try/catch blocks in `QuadGK.cachedrule`, so use
the fixed rules with it. If you need an adaptive rule, differentiate with ForwardDiff.

## Automatic differentiation with Enzyme

The native fixed rules support reverse-mode differentiation with Enzyme.

```julia
using Hubble, Enzyme

distance(om) = comoving_radial_distance(FlatLCDM(67.0, om), 1.5)
Enzyme.gradient(Enzyme.Reverse, distance, 0.315)
```

For grid solutions, construct the grid inside the differentiated function, as a `Vector`
(for example `collect(range(0, 2; length = 65))`): Enzyme can fail on a range grid. When
`solve` stores a shared constant grid in the returned solution, Enzyme can raise an activity
error ([issue #40](https://github.com/binado/Hubble.jl/issues/40)). For a shared grid,
enable runtime activity checks.

```julia
const GRID = collect(range(0.0, 2.0; length = 65))
loss(om) = sum(luminosity_distance(solve(FlatLCDM(67.0, om); grid = GRID)))
Enzyme.gradient(Enzyme.set_runtime_activity(Enzyme.Reverse), loss, 0.315)
```
