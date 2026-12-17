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
background
BackgroundSolver
CosmologySolution
BackgroundCosmology.hermite_interpolator
BackgroundCosmology.pchip_interpolator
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
GaussLegendreRule
integrate
```
