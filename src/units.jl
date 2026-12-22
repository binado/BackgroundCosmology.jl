# Units are selected by the type of `H₀`: every dimensional result is a dimensionless
# integral times the Hubble distance or time, so results only need quantity methods for
# those two. This file also holds the quantity constructors, the conversion back to a
# plain cosmology (`ustrip`) and the conversion of time inputs to Gyr.

const Quantities = Union{AbstractQuantity, AbstractRealQuantity}

# `H₀` in symbolic km/s/Mpc, so that `ustrip` gives the number the plain methods expect.
# `uconvert` throws a `DimensionError` unless `H₀` is an inverse time.
function _to_hubble_units(H₀)
    units = us"km/s/Constants.Mpc"
    return ustrip(uconvert(units, uexpand(H₀))) * units
end

# Every builder ends in one of these three. Each calls the fully parameterized constructor,
# which does not dispatch back here. The `::Number` annotations avoid an ambiguity with the
# default constructors.
function LCDM(H₀::Quantities, Ωₘ::Number, k::AbstractCurvature)
    h = _to_hubble_units(H₀)
    return LCDM{typeof(k), typeof(h), typeof(Ωₘ)}(h, Ωₘ, k)
end

function WCDM(H₀::Quantities, Ωₘ::Number, k::AbstractCurvature, w0::Number)
    h = _to_hubble_units(H₀)
    return WCDM{typeof(k), typeof(h), typeof(Ωₘ), typeof(w0)}(h, Ωₘ, k, w0)
end

function W0WaCDM(H₀::Quantities, Ωₘ::Number, k::AbstractCurvature, w0::Number, wa::Number)
    h = _to_hubble_units(H₀)
    C = W0WaCDM{typeof(k), typeof(h), typeof(Ωₘ), typeof(w0), typeof(wa)}
    return C(h, Ωₘ, k, w0, wa)
end

function _hubble_distance(H₀::Quantities)
    return _hubble_distance(ustrip(H₀)) * us"Constants.Mpc"
end

function _hubble_time_gyr(H₀::Quantities)
    return _hubble_time_gyr(ustrip(H₀)) * us"Gyr"
end

# Only applied to results built from the two methods above, so already in native units.
_value(x::Quantities) = ustrip(x)

"""
    ustrip(c::AbstractCosmology)

Return the equivalent cosmology with a plain Hubble parameter in km/s/Mpc.
The model family, geometry and other parameters are unchanged. Cosmologies
with a numeric Hubble parameter are returned unchanged.

This extends `DynamicQuantities.ustrip`, so load DynamicQuantities.jl to call it.
A custom `AbstractCosmology` with a quantity-valued `H₀` needs its own method,
which [`redshift_at_lookback_time`](@ref) also relies on.
"""
ustrip(c::AbstractCosmology) = _strip_cosmology(c, H₀(c))

_strip_cosmology(c, h) = c

function _strip_cosmology(c::LCDM, h::Quantities)
    return LCDM(ustrip(h), Ωₘ(c), c.curvature)
end

function _strip_cosmology(c::WCDM, h::Quantities)
    return WCDM(ustrip(h), Ωₘ(c), c.curvature, c.w0)
end

function _strip_cosmology(c::W0WaCDM, h::Quantities)
    return W0WaCDM(ustrip(h), Ωₘ(c), c.curvature, c.w0, c.wa)
end

_strip_cosmology(c::AbstractCosmology, ::Quantities) = throw(ArgumentError(
    "define DynamicQuantities.ustrip(::$(typeof(c))) returning the same cosmology " *
        "with H₀ as a plain number in km/s/Mpc",
))

function _time_gyr(t::Quantities)
    units = us"Gyr"
    # Avoid a round-trip through SI for the native symbolic unit, in particular
    # to preserve exactly the age boundary returned by age(c).
    if dimension(t) isa AbstractSymbolicDimensions && dimension(t) == dimension(units)
        return ustrip(t)
    end
    return ustrip(uconvert(units, uexpand(t)))
end
