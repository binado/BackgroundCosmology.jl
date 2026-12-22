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
`age(c, 0)` map to `Inf`. Negative and NaN times throw a `DomainError`, as does
a cosmology whose `age(c, 0)` is not finite and positive.

The boundary is exact for times in Gyr. A time converted from another unit is
subject to rounding, so `age(c)` expressed in seconds may give a very large
finite redshift instead of `Inf`.

For a cosmology with a Big Bang, the inverse is unique. Models without one, such
as a bounce or de Sitter (`Ωₘ = 0` with a cosmological constant), are not
supported and may throw. Flat ΛCDM with `1e-3 ≤ Ωₘ < 1` uses the analytic
inverse; other models use safeguarded Newton iterations in
`(1+z)^(-3/2)`. The scalar interior solution supports ForwardDiff.
"""
function redshift_at_lookback_time(c::AbstractCosmology, t::Number)
    t = _checked_lookback_time(t)
    c = ustrip(c)
    return _invert_age(c, t, age(c, 0), _AGE_ALG)
end

function _checked_lookback_time(t)
    t = _time_gyr(t)
    t >= zero(t) || throw(DomainError(t, "lookback time must be nonnegative"))
    return t
end

# `age0` is the age today in Gyr as computed by `integrator`, which the root solve reuses so
# that both ends of `age0 - t` come from the same quadrature.
function _invert_age(c, t, age0, integrator)
    isfinite(age0) && age0 > 0 ||
        throw(DomainError(
            age0,
            "age(c, 0) must be finite and positive: check H₀ and the density parameters",
        ))
    target = age0 - t
    iszero(t) && return zero(target)
    target <= zero(target) && return oftype(target, Inf)
    return _redshift_from_age(c, target, age0, integrator)
end

function _redshift_from_age(c::FlatLCDM, target, age0, integrator)
    om = Ωₘ(c)
    # The analytic inverse is exact, but `target` comes from the quadrature age. At small
    # Ωₘ the difference between the two is strongly amplified in z, whereas Newton inverts
    # the same quadrature that produced `target`.
    if 1.0e-3 <= om < 1
        root = sqrt(1 - om)
        w = sqrt(om) / root * sinh(3 * root * target / (2 * hubble_time(c)))
        return _redshift_from_scale(w)
    end
    return _inverse_age_newton(c, target, age0, integrator)
end

_redshift_from_age(c::AbstractCosmology, target, age0, integrator) = _inverse_age_newton(
    c,
    target,
    age0,
    integrator,
)

_redshift_from_scale(w) = inv(cbrt(w)^2) - 1

# Solve `_age(c, z(w), integrator) = target` for w = (1+z)^(-3/2) in (0, 1]. Age increases with w, so
# [lo, hi] brackets the root and a Newton step leaving it is replaced by bisection.
function _inverse_age_newton(c::AbstractCosmology, target, age0, integrator)
    tH = hubble_time(c)
    lo, hi = zero(target), one(target)
    w = target / age0
    residual = zero(target)
    for _ in 1:64
        z = _redshift_from_scale(w)
        residual = _age(c, z, integrator) - target
        slope = (2 * tH) / (3 * w * E(c, z))
        next = w - residual / slope
        # Take a Newton correction even at a converged primal root, so dual
        # derivatives are recovered rather than inherited from a bracket.
        if abs(residual) <= 8 * eps(one(target)) * target
            return _redshift_from_scale(next)
        end
        if residual > 0
            hi = w
        else
            lo = w
        end
        w = lo < next < hi ? next : (lo + hi) / 2
    end
    error(
        "inverse lookback time failed to converge for $c at a lookback time of " *
            "$(age0 - target) Gyr (last residual $residual Gyr). The model may have no " *
            "Big Bang, or be near-loitering, where the age quadrature is unreliable.",
    )
end
