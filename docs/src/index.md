# Hubble.jl

Hubble.jl computes distances, volumes, and cosmic times for FLRW
cosmologies. It supports ΛCDM, wCDM, and w₀wₐCDM, flat or curved, with no radiation.

Inputs and outputs are plain numbers by default. The Hubble constant is in km/s/Mpc,
distances are in Mpc, and times are in Gyr. Quantities are also [supported](getting-started.md#Units).

For a single redshift, call an observable directly. To reuse the integrated
background across many queries, solve on a grid first.

```@example
using Hubble
using DataInterpolations: CubicHermiteSpline

c = cosmology()
alg = BackgroundSolver(; interpolator = CubicHermiteSpline)
sol = solve(c, alg; grid = range(0.0, 3.0; length = 301))
(; direct = luminosity_distance(c, 1.234),
   interpolated = luminosity_distance(sol, 1.234))
```

- [Getting Started](getting-started.md) covers installation, models, units, and basic usage.
- Tutorials:
  - [Curved Cosmologies](tutorials/curvature.md) — open and closed models, type-level geometry, and edge cases.
  - [Grids and Interpolation](tutorials/grids-and-interpolation.md) — grid-only solutions, skipping integrals, DataInterpolations.jl, and custom interpolators.
  - [Quadrature and Autodiff](tutorials/quadrature-and-autodiff.md) — built-in rules, optional Integrals.jl algorithms, particle horizons, and automatic differentiation with ForwardDiff, Mooncake, and Enzyme.
  - [Compiling with Reactant](tutorials/reactant.md) — tracing scalar and grid-only evaluations with Reactant.jl.
- [API Reference](api.md) describes the public types and functions.
