"""
    AbstractCosmology

Abstract supertype for flat FLRW cosmologies without radiation. All quantities are plain
numbers: `H₀` in km/s/Mpc, distances in Mpc, times in Gyr.
"""
abstract type AbstractCosmology end

"""
    FlatLCDM(H₀, Ωₘ)

Flat ΛCDM cosmology (`w = -1`, radiation-free).
"""
struct FlatLCDM{TH₀ <: Number, TΩₘ <: Number} <: AbstractCosmology
    H₀::TH₀
    Ωₘ::TΩₘ
end

"""
    FlatWCDM(H₀, Ωₘ, w0)

Flat wCDM cosmology with constant dark-energy equation of state `w0`.
"""
struct FlatWCDM{TH₀ <: Number, TΩₘ <: Number, Tw0 <: Number} <: AbstractCosmology
    H₀::TH₀
    Ωₘ::TΩₘ
    w0::Tw0
end

"""
    FlatW0WaCDM(H₀, Ωₘ, w0, wa)

Flat w0waCDM (CPL) cosmology: `w(z) = w0 + wa·z/(1+z)`.
"""
struct FlatW0WaCDM{TH₀ <: Number, TΩₘ <: Number, Tw0 <: Number, Twa <: Number} <: AbstractCosmology
    H₀::TH₀
    Ωₘ::TΩₘ
    w0::Tw0
    wa::Twa
end

"""    H₀(c) -> Number

Present-day Hubble parameter in km/s/Mpc."""
H₀(c::AbstractCosmology) = c.H₀

"""    Ωₘ(c) -> Number

Present-day matter density parameter."""
Ωₘ(c::AbstractCosmology) = c.Ωₘ

Base.broadcastable(c::AbstractCosmology) = Ref(c)

"""
    cosmology(; H₀ = 67.66, Ωₘ = 0.30966, w0 = nothing, wa = nothing)

Build a flat cosmology. The type follows which keywords are given: neither `w0` nor `wa`
→ [`FlatLCDM`](@ref); `w0` only → [`FlatWCDM`](@ref); both → [`FlatW0WaCDM`](@ref).
`wa` without `w0` is an error. The defaults are Planck 2018 (TT,TE,EE+lowE+lensing+BAO).

    cosmology(::Type{C}, h::NamedTuple)
    cosmology(h::NamedTuple)

Build from a hyperparameter `NamedTuple`; fields beyond those of `C` are ignored. Without
`C`, the type is inferred from the keys (`:wa` → `FlatW0WaCDM`, `:w0` → `FlatWCDM`, else
`FlatLCDM`).
"""
function cosmology(; H₀ = 67.66, Ωₘ = 0.30966, w0 = nothing, wa = nothing)
    return _cosmology(H₀, Ωₘ, w0, wa)
end

_cosmology(H₀, Ωₘ, ::Nothing, ::Nothing) = FlatLCDM(H₀, Ωₘ)
_cosmology(H₀, Ωₘ, w0::Number, ::Nothing) = FlatWCDM(H₀, Ωₘ, w0)
_cosmology(H₀, Ωₘ, w0::Number, wa::Number) = FlatW0WaCDM(H₀, Ωₘ, w0, wa)
function _cosmology(H₀, Ωₘ, ::Nothing, ::Number)
    throw(ArgumentError("`wa` requires `w0` to be given"))
end

function cosmology(::Type{C}, h::NamedTuple) where {C <: AbstractCosmology}
    return C(NamedTuple{fieldnames(C)}(h)...)
end

function cosmology(h::NamedTuple)
    :wa in keys(h) && return cosmology(FlatW0WaCDM, h)
    :w0 in keys(h) && return cosmology(FlatWCDM, h)
    return cosmology(FlatLCDM, h)
end

function (::Type{C})(h::NamedTuple) where {C <: AbstractCosmology}
    return cosmology(C, h)
end

"""
    w(c::AbstractCosmology, z) -> Number

Dark-energy equation of state `w(z)`.
"""
w(::FlatLCDM, z) = -one(z)
w(c::FlatWCDM, z) = c.w0
w(c::FlatW0WaCDM, z) = c.w0 + c.wa * z / (1 + z)

# ρ_DE(z) / ρ_DE(0): the closed-form integral of `w` through the Friedmann equation.
_de_density_ratio(::FlatLCDM, z) = one(z)
_de_density_ratio(c::FlatWCDM, z) = (1 + z)^(3 * (1 + c.w0))
function _de_density_ratio(c::FlatW0WaCDM, z)
    return (1 + z)^(3 * (1 + c.w0 + c.wa)) * exp(-3 * c.wa * z / (1 + z))
end

"""
    E(c::AbstractCosmology, z) -> Number

Dimensionless Hubble parameter `E(z) = H(z) / H₀`.
"""
function E(c::AbstractCosmology, z::Number)
    return sqrt(Ωₘ(c) * (1 + z)^3 + (1 - Ωₘ(c)) * _de_density_ratio(c, z))
end

# Integrands of the two cumulative integrals: d(d_c/d_h)/dz and d(t_L H₀)/dz.
_distance_integrand(z, c) = inv(E(c, z))
_lookback_integrand(z, c) = _distance_integrand(z, c) / (1 + z)

"""
    hubble_parameter(c::AbstractCosmology, z) -> Number

Hubble parameter `H(z)` in km/s/Mpc.
"""
hubble_parameter(c::AbstractCosmology, z::Number) = H₀(c) * E(c, z)
