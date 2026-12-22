# Units are selected by the type of `H₀`: every dimensional result is a dimensionless
# integral times the Hubble distance or time, so results only need quantity methods for
# those two. This file also holds the unit conversions of `H₀` and time inputs, and the
# conversion back to a plain cosmology (`ustrip`).

# The number of `unit`s in `q`. Throws a `DimensionError` if their dimensions differ.
_ustrip_to(unit, q) = ustrip(u"1", uexpand(q / unit))

# Applied by the model constructors: a quantity `H₀` is stored in symbolic km/s/Mpc, so that
# `ustrip` gives the number the plain methods expect.
_native_H₀(H₀) = H₀
function _native_H₀(H₀::UnionAbstractQuantity)
    units = us"km/s/Constants.Mpc"
    return _ustrip_to(units, H₀) * units
end

function _hubble_distance(H₀::UnionAbstractQuantity)
    return _hubble_distance(ustrip(H₀)) * us"Constants.Mpc"
end

function _hubble_time_gyr(H₀::UnionAbstractQuantity)
    return _hubble_time_gyr(ustrip(H₀)) * us"Gyr"
end

"""
    ustrip(c::AbstractCosmology)

Return the equivalent cosmology with a plain Hubble parameter in km/s/Mpc.
The model family, geometry and other parameters are unchanged. Cosmologies
with a numeric Hubble parameter are returned unchanged.

This extends `DynamicQuantities.ustrip`, so load DynamicQuantities.jl to call it.
A custom `AbstractCosmology` with a quantity-valued `H₀` needs its own method,
which [`redshift_at_lookback_time`](@ref) also relies on.
"""
ustrip(c::AbstractCosmology) = _strip_custom(c, H₀(c))
ustrip(c::LCDM) = LCDM(ustrip(H₀(c)), Ωₘ(c), c.curvature)
ustrip(c::WCDM) = WCDM(ustrip(H₀(c)), Ωₘ(c), c.curvature, c.w0)
ustrip(c::W0WaCDM) = W0WaCDM(ustrip(H₀(c)), Ωₘ(c), c.curvature, c.w0, c.wa)

_strip_custom(c, h) = c
_strip_custom(c, ::UnionAbstractQuantity) = throw(ArgumentError(
    "define DynamicQuantities.ustrip(::$(typeof(c))) returning the same cosmology " *
        "with H₀ as a plain number in km/s/Mpc",
))

_time_gyr(t::UnionAbstractQuantity) = _ustrip_to(us"Gyr", t)
