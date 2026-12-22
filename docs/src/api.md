# API Reference

```@meta
CurrentModule = Hubble
```

## Models and expansion

```@docs
AbstractCosmology
Hubble.AbstractCurvature
Hubble.Flat
Hubble.Curved
LCDM
WCDM
W0WaCDM
FlatLCDM
FlatWCDM
FlatW0WaCDM
cosmology
H₀
Ωₘ
Ωₖ
E
hubble_parameter
w
```

## Solving on a grid

```@docs
solve
BackgroundSolver
CosmologySolution
Hubble.interpolant
```

## Distances and volumes

```@docs
hubble_distance
comoving_radial_distance
comoving_transverse_distance
angular_diameter_distance
luminosity_distance
distmod
comoving_volume
comoving_volume_element
```

## Times and conversions

```@docs
hubble_time
age
lookback_time
redshift_at_lookback_time
Hubble.ustrip(::AbstractCosmology)
```

## Quadrature

Every integral is a one-dimensional
[Integrals.jl](https://github.com/SciML/Integrals.jl) problem. The direct functions use fixed
Gauss–Legendre rules; the `integrator`/`age_integrator` of [`BackgroundSolver`](@ref) accept any
`SciMLBase.AbstractIntegralAlgorithm`, or an `(algorithm, kwargs::NamedTuple)` tuple. Custom
schemes are implemented as Integrals.jl algorithms.
