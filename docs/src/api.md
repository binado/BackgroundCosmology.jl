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

The default rules use Gauss–Legendre quadrature, and fixed rules come from
[AbstractQuadratureRules.jl](https://github.com/binado/AbstractQuadratureRules.jl). Loading Integrals.jl also enables its
algorithms in [`BackgroundSolver`](@ref), optionally paired with solver keywords.
`Hubble.GaussLegendreRule(n)` is AbstractQuadratureRules.jl's Gauss–Legendre rule with `n`
nodes.

```@docs
Hubble.integrate
Hubble.integrate_cumulative
```
