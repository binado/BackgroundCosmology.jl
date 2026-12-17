# BackgroundCosmology.jl

BackgroundCosmology.jl computes distances, volumes, and cosmic times for flat FLRW
cosmologies. It supports flat ΛCDM, wCDM, and w₀wₐCDM, with no radiation or curvature.

Inputs and outputs are plain numbers. The Hubble constant is in km/s/Mpc, distances
are in Mpc, and times are in Gyr.

For a single redshift, call an observable directly. To reuse the integrated
background across many queries, solve on a grid first.

```@example
using BackgroundCosmology
using DataInterpolations: CubicHermiteSpline

c = cosmology()
alg = BackgroundSolver(; interpolator = CubicHermiteSpline)
sol = solve(c, alg; grid = range(0.0, 3.0; length = 301))
(; direct = luminosity_distance(c, 1.234),
   interpolated = luminosity_distance(sol, 1.234))
```

- [Getting Started](getting-started.md) covers installation, models, and worked examples.
- [API Reference](api.md) describes the public types and functions.
