# API Reference

```@meta
CurrentModule = BackgroundCosmology
```

## Models and expansion

```@docs
AbstractCosmology
FlatLCDM
FlatWCDM
FlatW0WaCDM
cosmology
H₀
Ωₘ
E
hubble_parameter
w
```

## Solving on a grid

```@docs
solve
BackgroundSolver
CosmologySolution
BackgroundCosmology.interpolant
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
distance_and_volume_grid
```

## Times and conversions

```@docs
age
lookback_time
hubble_constant_si
METERS_PER_MPC
```

## Quadrature

Every integral is a one-dimensional
[Integrals.jl](https://github.com/SciML/Integrals.jl) problem, so the `integrator` keyword of the
direct functions and the `integrator`/`age_integrator` of [`BackgroundSolver`](@ref) accept any
`SciMLBase.AbstractIntegralAlgorithm`, or an `(algorithm, kwargs::NamedTuple)` tuple. Custom
schemes are implemented as Integrals.jl algorithms.
