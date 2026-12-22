module BackgroundCosmologyDynamicQuantitiesExt

# Units are selected by the type of `H₀`: every dimensional result is a dimensionless
# integral times the Hubble distance or time, so only those two and the constructors need
# methods here.

using BackgroundCosmology: AbstractCurvature, BackgroundCosmology, LCDM, W0WaCDM, WCDM
using DynamicQuantities:
    @us_str,
    AbstractQuantity,
    AbstractRealQuantity,
    uconvert,
    uexpand,
    ustrip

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
function BackgroundCosmology.LCDM(H₀::Quantities, Ωₘ::Number, k::AbstractCurvature)
    h = _to_hubble_units(H₀)
    return LCDM{typeof(k), typeof(h), typeof(Ωₘ)}(h, Ωₘ, k)
end

function BackgroundCosmology.WCDM(
    H₀::Quantities,
    Ωₘ::Number,
    k::AbstractCurvature,
    w0::Number,
)
    h = _to_hubble_units(H₀)
    return WCDM{typeof(k), typeof(h), typeof(Ωₘ), typeof(w0)}(h, Ωₘ, k, w0)
end

function BackgroundCosmology.W0WaCDM(
    H₀::Quantities,
    Ωₘ::Number,
    k::AbstractCurvature,
    w0::Number,
    wa::Number,
)
    h = _to_hubble_units(H₀)
    C = W0WaCDM{typeof(k), typeof(h), typeof(Ωₘ), typeof(w0), typeof(wa)}
    return C(h, Ωₘ, k, w0, wa)
end

function BackgroundCosmology._hubble_distance(H₀::Quantities)
    return BackgroundCosmology._hubble_distance(ustrip(H₀)) * us"Constants.Mpc"
end

function BackgroundCosmology._hubble_time_gyr(H₀::Quantities)
    return BackgroundCosmology._hubble_time_gyr(ustrip(H₀)) * us"Gyr"
end

# Only applied to results built from the two methods above, so already in native units.
BackgroundCosmology._value(x::Quantities) = ustrip(x)

end
