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

```@docs
integrate
```

Fixed rules such as `GaussLegendreRule` are provided by
[AbstractQuadratureRules.jl](https://github.com/binado/AbstractQuadratureRules.jl).
