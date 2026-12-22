"""
    hubble_time(c) -> Number

Hubble time `1/H₀` in Gyr. Returns a plain number for numeric H₀, or a
symbolic Gyr quantity for quantity-valued H₀.
"""
hubble_time(c::AbstractCosmology) = _hubble_time_gyr(H₀(c))

# ∫₀^{√a} 2 ds / (s E(1/s² - 1)): the cosmic age in units of 1/H₀, with a = 1/(1+z) and
# s = √a. The integrand behaves like s²/√Ωₘ as s → 0 (matter domination), so unlike the
# 1/(a E) form in `a` it is smooth at the lower end and a fixed Gauss–Legendre rule
# converges geometrically.
_age_integrand(s, c) = 2 * inv(s * E(c, inv(s^2) - 1))

# Age in Gyr with an explicit algorithm, shared by `age` and `solve`.
function _age(c::AbstractCosmology, z::Number, integrator)
    s_max = sqrt(inv(1 + z))
    integral = _integrate(_age_integrand, zero(s_max), s_max, c, integrator)
    return hubble_time(c) * integral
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

_time_gyr(t::Number) = t

"""
    redshift_at_lookback_time(c, t) -> Number

Invert [`lookback_time`](@ref), returning a dimensionless redshift. Plain
times are in Gyr; time quantities are converted to Gyr independently of the
units of the cosmology. Zero maps to zero, and times at or beyond
`age(c, 0)` map to `Inf`. Negative and NaN times throw a `DomainError`.

For a cosmology with a Big Bang, the inverse is unique. Flat ΛCDM with
positive matter and cosmological-constant densities uses the analytic
inverse; other models use the ITP bracketing method in
`(1+z)^(-3/2)`. The scalar interior solution supports ForwardDiff.
"""
function redshift_at_lookback_time(c::AbstractCosmology, t::Number)
    t = _time_gyr(t)
    t >= zero(t) || throw(DomainError(t, "lookback time must be nonnegative"))
    c = ustrip(c)
    age0 = age(c, 0)
    target = age0 - t
    iszero(t) && return zero(target)
    target <= zero(target) && return oftype(target, Inf)
    return _redshift_from_age(c, target, age0)
end

function _redshift_from_age(c::FlatLCDM, target, age0)
    om = Ωₘ(c)
    if 0 < om < 1
        root = sqrt(1 - om)
        w = sqrt(om) / root * sinh(3 * root * target / (2 * hubble_time(c)))
        return _redshift_from_scale(w)
    end
    return _inverse_age_itp(c, target, age0)
end

_redshift_from_age(c::AbstractCosmology, target, age0) = _inverse_age_itp(c, target, age0)

_redshift_from_scale(w) = inv(cbrt(w)^2) - 1

function _inverse_age_residual(w, (c, target, age0))
    iszero(w) && return -target
    w == one(w) && return age0 - target
    return age(c, _redshift_from_scale(w)) - target
end

function _inverse_age_itp(c, target, age0)
    prob = IntervalNonlinearProblem(
        _inverse_age_residual,
        (zero(target), one(target)),
        (c, target, age0),
    )
    sol = solve(prob, ITP(); abstol = eps(target / age0))
    successful_retcode(sol) || error("inverse lookback time failed: $(sol.retcode)")
    w = sol.u
    z = _redshift_from_scale(w)
    # One analytic correction recovers precise implicit derivatives for
    # cosmology parameters, which SciML treats as captured dual-valued state.
    slope = (2 * hubble_time(c)) / (3 * w * E(c, z))
    return _redshift_from_scale(w - (age(c, z) - target) / slope)
end
