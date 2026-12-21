"""
    hubble_distance(c) -> Number

Hubble distance `c / H₀` in Mpc.
"""
hubble_distance(c::AbstractCosmology) = SPEED_OF_LIGHT_KM_S / H₀(c)

# dz′/E(z′) in the variable u = 1 - 1/√(1+z′), so that z′ = u(2 - u)/s² with s = 1 - u.
function _radial_integrand(u, c)
    s = 1 - u
    return 2 / (s^3 * E(c, u * (2 - u) / s^2))
end

"""
    comoving_radial_distance(c, z) -> Number

Line-of-sight comoving distance `d_c(z) = (c/H₀) ∫₀ᶻ dz′/E(z′)` in Mpc.

The integral is taken in `u = 1 - 1/√(1+z′)` over `[0, 1 - 1/√(1+z)]`, which compresses the
high-redshift tail: `z = Inf` gives the particle horizon. That horizon is infinite without
matter (`Ωₘ = 0`), which is not detected: the result at `z = Inf` is then meaningless.

`integrator` is any [Integrals.jl](https://github.com/SciML/Integrals.jl) algorithm, or an
`(algorithm, kwargs)` tuple such as `(QuadGKJL(), (; reltol = 1e-12))`. At `z = Inf` it must be
an open rule, since the integrand is a removable `0·∞` at `u = 1`. The default is one fixed
40-node Gauss–Legendre rule (no adaptive branching, so ForwardDiff duals propagate).

All the distance and volume functions below forward `integrator` to this integral.
"""
function comoving_radial_distance(
        c::AbstractCosmology, z::Number; integrator = _SCALAR_ALG
    )
    # u = 1 - s with s = 1/√(1+z′), the variable `age` integrates in. Working in `u` and
    # forming the upper limit with `expm1` keeps full relative accuracy at small `z`.
    u_max = -expm1(-log1p(z) / 2)
    integral = _integrate(_radial_integrand, zero(u_max), u_max, c, integrator)
    return hubble_distance(c) * integral
end

"""
    comoving_transverse_distance(c, z) -> Number

Transverse comoving distance in Mpc. The models are flat, so this is
[`comoving_radial_distance`](@ref).
"""
function comoving_transverse_distance(c::AbstractCosmology, z::Number; kwargs...)
    return comoving_radial_distance(c, z; kwargs...)
end

"""
    angular_diameter_distance(c, z) -> Number

Angular-diameter distance `d_c / (1 + z)` in Mpc.
"""
function angular_diameter_distance(c::AbstractCosmology, z::Number; kwargs...)
    return comoving_transverse_distance(c, z; kwargs...) / (1 + z)
end

"""
    luminosity_distance(c, z) -> Number

Luminosity distance `(1 + z) d_c` in Mpc.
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

Full-sky comoving volume `4π d_c³ / 3` out to redshift `z`, in Mpc³ (flat models, so the
transverse and radial comoving distances coincide).
"""
function comoving_volume(c::AbstractCosmology, z::Number; kwargs...)
    return 4π / 3 * comoving_transverse_distance(c, z; kwargs...)^3
end

"""
    comoving_volume_element(c, z) -> Number

Comoving volume element **per steradian**, `dV_c/dz/dΩ = (c/H₀) d_c² / E(z)`, in
Mpc³ sr⁻¹ (same convention as Cosmology.jl). Multiply by `4π` for the all-sky value, which
is what [`distance_and_volume_grid`](@ref) tabulates.
"""
function comoving_volume_element(c::AbstractCosmology, z::Number; kwargs...)
    return hubble_distance(c) * comoving_transverse_distance(c, z; kwargs...)^2 / E(c, z)
end

"""
    distance_and_volume_grid(c::AbstractCosmology, z; integrator = <4-node Gauss–Legendre>)
    distance_and_volume_grid(sol::CosmologySolution, z = sol.grid)
        -> (; comoving_distance, luminosity_distance, differential_comoving_volume)

Tabulate three distance quantities on `z` in a single pass, sharing one `1/E(z)`
evaluation pass and one cumulative quadrature between them. Distances are in Mpc.

`differential_comoving_volume` is the **all-sky** `dV_c/dz = 4π × `
[`comoving_volume_element`](@ref), in Mpc³ per unit redshift — the `4π` lives here, not in
the redshift-distribution consumers, matching the Python `astrogwb` stack.

The redshift integral is composite: `integrator` (default a fixed 4-node Gauss–Legendre
rule) is applied on each grid interval, with `0` prepended internally — matching astrogwb's `distance_and_volume_grid`
to rounding error for the smooth integrand `1/E(z)`: `d_c = d_h · cumsum(∫ 1/E)`,
`d_L = (1+z) · d_c`, `dV_c/dz = 4π · d_h · d_c² / E(z)`. This is the efficient batched
path for models that already evaluate and normalize quantities on a redshift grid; the
scalar functions use a single 40-node rule in `1 - 1/√(1+z)` instead, which stays accurate at
high redshift where a coarse grid does not.

Pass a solution from [`solve`](@ref) to reuse its cumulative distance integral. On the
stored grid (the default) this needs no interpolation. Other redshifts need a solution
built with an `interpolator` (see [`BackgroundSolver`](@ref)), which interpolates the
integral there; `1/E(z)` is always evaluated exactly.

Takes the grid **array**, not `(z_min, z_max, n)`, so the caller's grid is the grid used
— there is no way for tabulation and interpolation to disagree about nodes. The grid must
be non-negative and strictly increasing, with at least one node (astrogwb's contract).
The caller is responsible for these preconditions; the grid is not validated. A
grid that does not start at zero is fine, because the cumulative comoving-distance
integral always starts from the internally prepended `d_c(0) = 0`. Prefix sums may
reassociate additions, so results agree to rounding error rather than bit for bit.
"""
function distance_and_volume_grid(
        c::AbstractCosmology, z::AbstractVector{<:Number}; integrator = _GRID_ALG
    )
    inv_E = inv.(E.(c, z))
    integral = _cumulative_integral(_distance_integrand, _interval_starts(z), z, c, integrator)
    d_h = hubble_distance(c)
    d_c = d_h .* integral
    return _distance_and_volume_grid(z, d_h, d_c, inv_E)
end

function _distance_and_volume_grid(z, d_h, d_c, inv_E)
    return (;
        comoving_distance = d_c,
        luminosity_distance = (1 .+ z) .* d_c,
        differential_comoving_volume = @. 4π * d_h * d_c^2 * inv_E
    )
end
