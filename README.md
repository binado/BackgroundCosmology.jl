# Hubble.jl

[![CI](https://github.com/binado/Hubble.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/binado/Hubble.jl/actions/workflows/CI.yml)
[![code style: fatou](https://img.shields.io/badge/code_style-fatou-black)](https://github.com/jolars/fatou)

FLRW background cosmology for gravitational-wave population work, with a
[Cosmology.jl](https://github.com/JuliaAstro/Cosmology.jl)-style API and plain numbers
by default (`H₀` in km/s/Mpc, distances in Mpc, times in Gyr).

## Installation

```julia
using Pkg
Pkg.add(url = "https://github.com/binado/AbstractQuadratureRules.jl")  # not yet registered
Pkg.add(url = "https://github.com/binado/Hubble.jl")
```

## Usage

### Direct evaluation

```julia
using Hubble

c = cosmology()                                                # FlatLCDM (Planck 2018)
c = cosmology(; H₀ = 67.0, Ωₘ = 0.315, w0 = -0.9, wa = 0.2)    # FlatW0WaCDM
c = cosmology(; H₀ = 67.0, Ωₘ = 0.315, Ωₖ = -0.01)             # curved LCDM (Ωₖ < 0: closed)
c = cosmology((H₀ = 67.0, Ωₘ = 0.315, extra = 1.2))            # NamedTuple; extra keys ignored

E(c, 1.0)                        # H(z) / H₀
luminosity_distance(c, 1.0)      # Mpc
comoving_radial_distance(c, 1.0) # Mpc
comoving_volume_element(c, 1.0)  # Mpc³ sr⁻¹ per unit redshift
age(c), lookback_time(c, 1.0)    # Gyr
```

### Repeated queries on a grid

Tabulate once per cosmology when evaluating at many redshifts, and optionally load
[DataInterpolations.jl](https://github.com/SciML/DataInterpolations.jl) to query between nodes:

```julia
using Hubble

c = cosmology()
z = range(0.0, 2.0; length = 201)
sol = solve(c; grid = z)                  # grid-only, no interpolation dependency

luminosity_distance(sol)                  # values on sol.grid (Mpc)
4π .* comoving_volume_element(sol)        # all-sky dV_c/dz (Mpc³ per unit redshift)
age(sol)                                  # ages on sol.grid (Gyr)

using DataInterpolations
alg = BackgroundSolver(; interpolator = CubicHermiteSpline)
itp = solve(c, alg; grid = z)
luminosity_distance(itp, 1.235)           # scalar query
lookback_time(itp, [0.25, 1.235])         # vector query
```

See the [documentation](https://binado.github.io/Hubble.jl/dev/) for tutorials on
curved cosmologies, grids and custom interpolators, quadrature and automatic differentiation,
and Reactant compilation.

## Features

- Flat and curved ΛCDM, wCDM, and w₀wₐCDM models without radiation
- Unitless API (`H₀` in km/s/Mpc, distances in Mpc, times in Gyr) using LAL constants
- Units: a [DynamicQuantities.jl](https://github.com/SymbolicML/DynamicQuantities.jl) `H₀`, such as `67.7us"km/s/Constants.Mpc"`, gives quantity results
- Fixed-order Gauss–Legendre quadrature by default for ForwardDiff compatibility
- CommonSolve grid tabulation with optional DataInterpolations.jl interpolation
- Optional Integrals.jl support for custom and adaptive quadrature
- Optional Reactant.jl compilation for scalar and grid-only queries

## Development

```sh
just fmt             # format with Fatou
just test            # Pkg.test() on Julia 1.12
just test-reactant   # opt-in Reactant CPU tests (separate environment)
```

Build the documentation locally with Julia 1.12 and serve `docs/build/1` to preview:

```sh
julia --project=docs -e 'using Pkg; Pkg.instantiate()'
julia --project=docs docs/make.jl
```

GitHub Actions checks documentation builds on pull requests and deploys to GitHub Pages from
`main` and `v*` tags.

## License

[MIT License](LICENSE).
