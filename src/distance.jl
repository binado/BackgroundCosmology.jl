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
Mpc³ sr⁻¹ (same convention as Cosmology.jl). Multiply by `4π` for the all-sky value.
"""
function comoving_volume_element(c::AbstractCosmology, z::Number; kwargs...)
    return hubble_distance(c) * comoving_transverse_distance(c, z; kwargs...)^2 / E(c, z)
end
