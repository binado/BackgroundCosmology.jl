# ∫₀^{√a} 2 ds / (s E(1/s² - 1)): the cosmic age in units of 1/H₀, with a = 1/(1+z) and
# s = √a. The integrand behaves like s²/√Ωₘ as s → 0 (matter domination), so unlike the
# 1/(a E) form in `a` it is smooth at the lower end and a fixed Gauss–Legendre rule
# converges geometrically.
_age_integrand(s, c) = 2 * inv(s * E(c, inv(s^2) - 1))

function _age_integral(c::AbstractCosmology, z::Number, integrator)
    s_max = sqrt(inv(1 + z))
    return _integrate(_age_integrand, zero(s_max), s_max, c, integrator)
end

"""
    age(c, z = 0) -> Number

Age of the universe at redshift `z` in Gyr, `(1/H₀) ∫₀ᵃ da′ / (a′ E(a′))` with
`a = 1/(1+z)`. Integrated in `√a`, which removes the matter-era endpoint singularity
(radiation is not modeled), by `integrator` (any Integrals.jl algorithm or `(algorithm, kwargs)` tuple, which must be an open
rule since the integrand is a removable `0·∞` at the lower endpoint); the default is a fixed
64-node Gauss–Legendre rule.
"""
function age(c::AbstractCosmology, z::Number = 0; integrator = _AGE_ALG)
    return _hubble_time_gyr(H₀(c)) * _age_integral(c, z, integrator)
end

"""
    lookback_time(c, z) -> Number

Time elapsed between redshift `z` and today, `age(c, 0) - age(c, z)`, in Gyr.
"""
function lookback_time(c::AbstractCosmology, z::Number; kwargs...)
    return age(c, 0; kwargs...) - age(c, z; kwargs...)
end
