"""
    hubble_distance(c) -> Number
    hubble_distance(sol, z) -> Number or vector

Hubble distance `c / H₀` in Mpc. With a redshift, return `c / H(z)` in Mpc.
"""
hubble_distance(c) = SPEED_OF_LIGHT_KM_S / H₀(c)

"""
    comoving_radial_distance(c, z) -> Number

Line-of-sight comoving distance `d_c(z) = (c/H₀) ∫₀ᶻ dz′/E(z′)` in Mpc. The integral is
evaluated by `method` (see [`integrate`](@ref)) over `[0, z]`; the default is one fixed
40-node Gauss–Legendre rule (no adaptive branching, so ForwardDiff duals propagate).

All the distance and volume functions below forward `method` to this integral.
"""
function comoving_radial_distance(
        c::AbstractCosmology, z::Number; method = _SCALAR_RULE
    )
    d_h = hubble_distance(c)
    integral = integrate(x -> inv(E(c, x)), zero(z), z, method)
    return d_h * integral
end

"""
    comoving_transverse_distance(c, z) -> Number

Transverse comoving distance `D_M` in Mpc. For the built-in flat models this
equals [`comoving_radial_distance`](@ref).
"""
function comoving_transverse_distance(c::AbstractCosmology, z::Number; kwargs...)
    return comoving_radial_distance(c, z; kwargs...)
end

"""
    angular_diameter_distance(c, z) -> Number

Angular-diameter distance `D_M / (1 + z)` in Mpc.
"""
function angular_diameter_distance(c::AbstractCosmology, z::Number; kwargs...)
    return comoving_transverse_distance(c, z; kwargs...) / (1 + z)
end

"""
    luminosity_distance(c, z) -> Number

Luminosity distance `(1 + z) D_M` in Mpc.
"""
function luminosity_distance(c::AbstractCosmology, z::Number; kwargs...)
    return (1 + z) * comoving_transverse_distance(c, z; kwargs...)
end

"""
    distmod(c, z) -> Number

Distance modulus `5 log₁₀(d_L / Mpc) + 25`.
"""
function distmod(c::AbstractCosmology, z::Number; kwargs...)
    return 5 * log10(luminosity_distance(c, z; kwargs...)) + 25
end

"""
    comoving_volume(c, z) -> Number

Full-sky comoving volume out to redshift `z`, in Mpc³. For flat models it is
`4π d_c³ / 3`.
"""
function comoving_volume(c::AbstractCosmology, z::Number; kwargs...)
    return 4π / 3 * comoving_transverse_distance(c, z; kwargs...)^3
end

"""
    comoving_volume_element(c, z) -> Number

Comoving volume element **per steradian**, `dV_c/dz/dΩ = (c/H₀) D_M² / E(z)`, in
Mpc³ sr⁻¹ (same convention as Cosmology.jl). Multiply by `4π` for the all-sky value, which
is what [`distance_and_volume_grid`](@ref) tabulates.
"""
function comoving_volume_element(c::AbstractCosmology, z::Number; kwargs...)
    return hubble_distance(c) * comoving_transverse_distance(c, z; kwargs...)^2 / E(c, z)
end

"""
    distance_and_volume_grid(c::AbstractCosmology, z; method = GaussLegendreRule(4))
    distance_and_volume_grid(sol::CosmologySolution, z = sol.grid)
    distance_and_volume_grid(sol, z)
        -> (; comoving_distance, luminosity_distance, differential_comoving_volume)

Tabulate three distance quantities on `z` in a single pass, sharing one `1/E(z)`
evaluation pass and one cumulative quadrature between them. Distances are in Mpc.

`differential_comoving_volume` is the **all-sky** `dV_c/dz = 4π × `
[`comoving_volume_element`](@ref), in Mpc³ per unit redshift — the `4π` lives here, not in
the redshift-distribution consumers, matching the Python `astrogwb` stack.

The redshift integral is composite: `method` (default a fixed 4-node Gauss–Legendre
rule) is applied on each grid interval, with `0` prepended internally — matching astrogwb's `distance_and_volume_grid`
to rounding error for the smooth integrand `1/E(z)`: `d_c = d_h · cumsum(∫ 1/E)`,
`d_L = (1+z) · d_c`, `dV_c/dz = 4π · d_h · d_c² / E(z)`. This is the efficient batched
path for models that already evaluate and normalize quantities on a redshift grid; the
scalar functions use a single 40-node rule over `[0, z]` instead.

Pass a solution from [`solve`](@ref) to reuse its cumulative distance integral.
The native solver uses the stored values on its grid and interpolates elsewhere.
Other solvers take explicit redshifts. The returned `comoving_distance` is radial,
while luminosity distance and differential volume use the transverse distance.

Takes the grid **array**, not `(z_min, z_max, n)`, so the caller's grid is the grid used
— there is no way for tabulation and interpolation to disagree about nodes. The grid must
be non-negative and strictly increasing, with at least one node (astrogwb's contract).
The caller is responsible for these preconditions; the grid is not validated. A
grid that does not start at zero is fine, because the cumulative comoving-distance
integral always starts from the internally prepended `d_c(0) = 0`. Prefix sums may
reassociate additions, so results agree to rounding error rather than bit for bit.
"""
function distance_and_volume_grid(
        c::AbstractCosmology, z::AbstractVector{<:Number}; method = _GRID_RULE
    )
    inv_E = inv.(E.(c, z))
    integral = _cumulative_integral(x -> inv(E(c, x)), _interval_starts(z), z, method)
    d_h = hubble_distance(c)
    d_c = d_h .* integral
    return _distance_and_volume_grid(z, d_h, d_c, inv_E)
end

function _distance_and_volume_grid(z, d_h, d_c, inv_E, d_m = d_c)
    return (;
        comoving_distance = d_c,
        luminosity_distance = (1 .+ z) .* d_m,
        differential_comoving_volume = @. 4π * d_h * d_m^2 * inv_E
    )
end
