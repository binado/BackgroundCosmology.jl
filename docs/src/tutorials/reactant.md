# Compiling with Reactant

```@meta
CurrentModule = Hubble
```

The built-in fixed Gauss–Legendre path supports
[Reactant.jl](https://github.com/EnzymeAD/Reactant.jl) compilation with traced cosmology
parameters, scalar redshifts, and redshift arrays. Reactant is optional and is not a hard
dependency of Hubble.jl.

## Scalar compilation

Use `track_numbers = true` in `Reactant.to_rarray` to make scalar inputs—including fields
inside a cosmology—vary at runtime. Plain Julia scalars are compiled as static constants.

```julia
using Reactant, Hubble

c = Reactant.to_rarray(cosmology(); track_numbers = true)
z = Reactant.to_rarray(0.5; track_numbers = true)

f = @compile luminosity_distance(c, z)
f(c, z)
```

Compiled functions can be reused with any new inputs of matching types and array shapes.

## Grid-only solutions

Loading Reactant activates `HubbleReactantExt`, allowing grid-only solutions
(`solve(c; grid = z)` with the default `interpolator = nothing`) to trace:

```julia
using Reactant, Hubble

c = Reactant.to_rarray(cosmology(); track_numbers = true)
# Validate the grid on the host before transferring it to Reactant.
z_grid = Reactant.to_rarray(collect(range(0.0, 2.0; length = 101)))

function distances(c, z)
    sol = solve(c, BackgroundSolver(; lookback = false); grid = z)
    return luminosity_distance(sol)
end

g = @compile distances(c, z_grid)
g(c, z_grid)
```

Prefer Reactant arrays for large grids so that interval integration and the cumulative sum
compile as array operations. Prefix sums may reassociate floating-point additions, so grid
results agree to floating-point rounding rather than bit for bit.

## Validation caveat

While Reactant traces a `TracedRArray` grid or `Hubble.FixedRule`, its element values are
unavailable on the host, so `HubbleReactantExt` skips element-wise value checks for traced
grids (`_check_grid`) and traced `FixedRule`s (node bounds, weight sum, and the `-1`
open-rule check for `age_integrator`). Rule lengths, 1-based indexing, and real element
types are still checked. You are responsible for passing a nonempty, finite, nonnegative,
strictly increasing grid and valid rule values; invalid traced inputs produce unspecified
results. Host arrays and ranges are still validated normally.

## Scope and limitations

Verified with Julia 1.12.5 and Reactant 0.2.318 on CPU with `Float64` calculations. The
opt-in test suite covers:

- All three dark-energy models (`LCDM`, `WCDM`, `W0WaCDM`), both flat and curved
- `E`, `hubble_parameter`, distance and volume functions, `age`, and `lookback_time`
- Grid-only solutions (`solve(c; grid = z)`), including custom and traced `Hubble.FixedRule`
  rules

Outside this tracing guarantee:

- `hubble_time`, `redshift_at_lookback_time` and `ustrip`, which the suite does not
  cover. The inverse branches on runtime values, so do not expect it to trace.
- Interpolated queries or any redshift off the stored grid (any non-`nothing`
  `interpolator`)
- Integrals.jl quadrature algorithms (fixed or adaptive)
- Models where `E² < 0`, which produce `NaN` under Reactant instead of throwing a
  `DomainError`

Run the opt-in Reactant CPU test suite in its isolated environment with:

```sh
just test-reactant
```
