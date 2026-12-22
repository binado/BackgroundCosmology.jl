# Units are selected by the type of `H₀`: every dimensional result is a dimensionless
# integral times the Hubble distance or time, so only those two, the constructors and
# `hubble_constant_si` need quantity methods.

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

# `AbstractRealQuantity` is a `Real`, so it needs its own method to take precedence over the
# plain one.
hubble_constant_si(H₀::AbstractQuantity) = _hubble_constant_si_quantity(H₀)
hubble_constant_si(H₀::AbstractRealQuantity) = _hubble_constant_si_quantity(H₀)

function _hubble_constant_si_quantity(H₀)
    return hubble_constant_si(ustrip(_to_hubble_units(H₀))) * us"s^-1"
end

# Only applied to results built from the two methods above, so already in native units.
_value(x::Quantities) = ustrip(x)
