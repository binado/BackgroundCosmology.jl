# Background solution interface

Use explicit redshifts to write code that accepts solutions from different solvers.
For example, this function converts a source-frame merger rate to an all-sky
observer-frame rate per unit redshift.

```@example interface
using BackgroundCosmology

function observed_rate(sol, z, rate)
    volume = comoving_volume_element(sol, z)
    return 4π .* volume .* rate.(z) ./ (1 .+ z)
end

sol = solve(cosmology(); grid = range(0.0, 3.0; length = 301))
observed_rate(sol, [0.2, 0.5, 1.0], z -> 1e-9 * (1 + z)^2)
```

## SymBoltz.jl

Install SymBoltz 2.3 or later in the 2.x series alongside BackgroundCosmology.
Import it by name because both packages export `CosmologySolution`.
The extension loads automatically. Each package keeps its own model construction
and numerical solver.

```julia
using BackgroundCosmology
import SymBoltz as SB

M = SB.ΛCDM()
prob = SB.CosmologyProblem(M, SB.parameters_Planck18(M); pt = false)
sol = solve(prob)
z = [0.2, 0.5, 1.0]

luminosity_distance(sol, z)
age(sol, 0.5)
table = distance_and_volume_grid(sol, z)
```

Use an expanding SymBoltz model with the standard metric `M.g`, conformal
lookback time `M.χ`, and evolution from the early universe to today.
The extension reads curvature from `M.K.Ω₀` when present. It converts
dimensionless distances to Mpc and integrates the scale factor over conformal
time for cosmic times in Gyr. Age is measured from the start of the numerical
evolution, neglecting the short interval before the default initial time.

The table evaluates the radial distance and expansion rate together, so
SymBoltz only has to find the conformal times for the requested redshifts once.
Its differential volume covers the full sky. The native solver's grid shortcuts
such as `age(sol)` are specific to solutions produced by BackgroundCosmology.

## Implementing a background

Extend these five functions on your own solution type. No common supertype is
required. Accept a scalar or vector of redshifts and return a scalar or vector
in the same order.

| Method | Result |
|---|---|
| `H₀(sol)` | Present Hubble parameter in km/s/Mpc |
| `E(sol, z)` | Dimensionless expansion rate H(z)/H₀ |
| `comoving_radial_distance(sol, z)` | Line-of-sight comoving distance in Mpc |
| `comoving_transverse_distance(sol, z)` | Transverse comoving distance in Mpc |
| `age(sol, z)` | Age in Gyr |

These methods provide defaults for `hubble_parameter`, `hubble_distance`,
`angular_diameter_distance`, `luminosity_distance`, `distmod`, `lookback_time`,
`comoving_volume_element` and `distance_and_volume_grid`. Specialize any of
them to reuse cached data or combine queries. Implement `comoving_volume`
separately for your geometry. The familiar spherical volume formula applies
only to flat space.
