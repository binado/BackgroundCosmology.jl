# ∫₀^{√a} 2 ds / (s E(1/s² - 1)): the cosmic age in units of 1/H₀, with a = 1/(1+z) and
# s = √a. The integrand behaves like s²/√Ωₘ as s → 0 (matter domination), so unlike the
# 1/(a E) form in `a` it is smooth at the lower end and a fixed Gauss–Legendre rule
# converges geometrically.
_age_integrand(s, c) = 2 * inv(s * E(c, inv(s^2) - 1))

# Age in Gyr with an explicit algorithm, shared by `age` and `solve`.
function _age(c::AbstractCosmology, z::Number, integrator)
    s_max = sqrt(inv(1 + z))
    integral = _integrate(_age_integrand, zero(s_max), s_max, c, integrator)
    return _hubble_time_gyr(H₀(c)) * integral
end

"""
    age(c, z = 0) -> Number

Age of the universe at redshift `z` in Gyr, `(1/H₀) ∫₀ᵃ da′ / (a′ E(a′))` with
`a = 1/(1+z)`. Integrated in `√a`, which removes the matter-era endpoint singularity
(radiation is not modeled), by a fixed 64-node Gauss–Legendre rule.
"""
age(c::AbstractCosmology, z::Number = 0) = _age(c, z, _AGE_ALG)

"""
    lookback_time(c, z) -> Number

Time elapsed between redshift `z` and today, `age(c, 0) - age(c, z)`, in Gyr.
"""
lookback_time(c::AbstractCosmology, z::Number) = age(c, 0) - age(c, z)
