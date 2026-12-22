"""Speed of light in km/s, from `DynamicQuantities.Constants.c` (exactly 299792458 m/s)."""
const SPEED_OF_LIGHT_KM_S = ustrip(Constants.c) / 1000

"""
    METERS_PER_MPC

Meters in one megaparsec: `1e6 * DynamicQuantities.Constants.pc`, the IAU parsec. In
`Float64` this is the same value as LAL's `LAL_PC_SI * 1e6` (`LALConstants.h`), astrogwb's
`MPC_IN_METERS` and GravitationalWaves.jl `GWParameterConversion.PC_SI * 1e6`.

[`hubble_constant_si`](@ref) and the cosmic-time factor `1/H₀` use this constant.
Distances in Mpc are `c/H₀`, which is independent of this factor.
"""
const METERS_PER_MPC = ustrip(Constants.pc) * 1.0e6

"""1 Gyr in seconds. Equal to `LAL_YRJUL_SI * 1e9` (Julian year, 365.25 days)."""
const SECONDS_PER_GYR = ustrip(u"yr") * 1.0e9

"""
    hubble_constant_si(H₀) -> Number

Hubble constant in s⁻¹. A plain `H₀` is in **km/s/Mpc** (as for an
[`AbstractCosmology`](@ref)) and gives a `Float64`. A quantity with dimensions of inverse
time gives a quantity in `us"s^-1"`; anything else throws a `DimensionError`. The
megaparsec is [`METERS_PER_MPC`](@ref).
"""
function hubble_constant_si(H₀_km_s_mpc::Real)
    return Float64(H₀_km_s_mpc) * 1000.0 / METERS_PER_MPC
end

# The number behind a result in the native units (Mpc, Gyr, ...), for the places that need a
# dimensionless value. `units.jl` strips quantities.
_value(x) = x

# 1 / H₀ in Gyr for H₀ in km/s/Mpc. `units.jl` adds the quantity method.
# Deliberately no `Float64` conversion, so ForwardDiff duals in `H₀` propagate.
_hubble_time_gyr(H₀_km_s_mpc::Number) = METERS_PER_MPC /
    (1000 * H₀_km_s_mpc) /
    SECONDS_PER_GYR
