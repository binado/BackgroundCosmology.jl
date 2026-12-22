"""
Speed of light in km/s, from the CODATA 2022 value in PhysicalConstants.jl (exactly
299792458 m/s by the SI definition, the same as `LAL_C_SI`).
"""
const SPEED_OF_LIGHT_KM_S = ustrip(u"km/s", float(SpeedOfLightInVacuum))

"""
    METERS_PER_MPC

Meters in one megaparsec: the IAU parsec as published by LAL, `LAL_PC_SI * 1e6`
(`LALConstants.h`). In `Float64` this is the same value as astrogwb's
`MPC_IN_METERS` and GravitationalWaves.jl `GWParameterConversion.PC_SI * 1e6`.

[`hubble_constant_si`](@ref) and the cosmic-time factor `1/H₀` use this constant.
Distances in Mpc are `c/H₀`, which is independent of this factor.
"""
const METERS_PER_MPC = 3.085677581491367278913937957796471611e16 * 1.0e6

"""1 Gyr in seconds. Equal to `LAL_YRJUL_SI * 1e9` (Julian year, 365.25 days)."""
const SECONDS_PER_GYR = 365.25 * 24 * 3600 * 1.0e9

"""
    hubble_constant_si(H₀_km_s_mpc::Real) -> Float64

Hubble constant in s⁻¹ from ``H_0`` in **km/s/Mpc** (same units as a plain `H₀` of an
[`AbstractCosmology`](@ref)). The megaparsec is [`METERS_PER_MPC`](@ref).
"""
function hubble_constant_si(H₀_km_s_mpc::Real)
    return Float64(H₀_km_s_mpc) * 1000.0 / METERS_PER_MPC
end

# The number behind a result in the native units (Mpc, Gyr, ...), for the places that need a
# dimensionless value. The units extension strips quantities.
_value(x) = x

# 1 / H₀ in Gyr for H₀ in km/s/Mpc. The units extension adds the quantity method.
# Deliberately no `Float64` conversion, so ForwardDiff duals in `H₀` propagate.
_hubble_time_gyr(H₀_km_s_mpc::Number) = METERS_PER_MPC /
    (1000 * H₀_km_s_mpc) /
    SECONDS_PER_GYR
