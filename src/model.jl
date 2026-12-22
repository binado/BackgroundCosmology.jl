"""
    AbstractCurvature

Spatial geometry of a cosmology, the type parameter of [`AbstractCosmology`](@ref):
[`Flat`](@ref) or [`Curved`](@ref).
"""
abstract type AbstractCurvature end

"""
    Flat()

Spatially flat geometry, `Ωₖ = 0` by construction.
"""
struct Flat <: AbstractCurvature end

"""
    Curved(Ωₖ)

Geometry with present-day curvature density `Ωₖ`: positive for open models, negative for
closed ones. The sign is a value, not a type, so a sampler can cross zero without changing
type, and `Curved(0.0)` is valid.
"""
struct Curved{T <: Number} <: AbstractCurvature
    Ωₖ::T
end

"""
    AbstractCosmology{K <: AbstractCurvature}

Abstract supertype for FLRW cosmologies without radiation. `K` is the geometry, so methods
can dispatch on `AbstractCosmology{Flat}` or `AbstractCosmology{<:Curved}`.

The type of `H₀` selects the units. A plain number is in km/s/Mpc and gives plain results:
distances in Mpc, volumes in Mpc³, times in Gyr. `H₀` may also be a DynamicQuantities.jl
quantity with dimensions of inverse time (otherwise a `DimensionError`). It is stored
in symbolic km/s/Mpc, and dimensional results are quantities in those same units, without
`sr` for [`comoving_volume_element`](@ref). `E`, `w` and [`distmod`](@ref) stay plain.
"""
abstract type AbstractCosmology{K <: AbstractCurvature} end

"""
    LCDM(H₀, Ωₘ, Ωₖ)

ΛCDM cosmology (`w = -1`, radiation-free) with curvature `Ωₖ`. [`FlatLCDM`](@ref) is the
flat case.

In strongly closed, low-matter models (e.g. `Ωₘ = 0.05`, `Ωₖ = -0.3`) `E(z)²` turns
negative at some redshift (a bounce, with no Big Bang). This is not validated: evaluations
that reach it throw a `DomainError` (`NaN` under Reactant).
"""
struct LCDM{K <: AbstractCurvature, TH₀ <: Number, TΩₘ <: Number} <: AbstractCosmology{K}
    H₀::TH₀
    Ωₘ::TΩₘ
    curvature::K

    function LCDM(H₀, Ωₘ::Number, k::AbstractCurvature)
        h = _native_H₀(H₀)
        return new{typeof(k), typeof(h), typeof(Ωₘ)}(h, Ωₘ, k)
    end
end

"""
    WCDM(H₀, Ωₘ, Ωₖ, w0)

wCDM cosmology with curvature `Ωₖ` and constant dark-energy equation of state `w0`.
[`FlatWCDM`](@ref) is the flat case.
"""
struct WCDM{K <: AbstractCurvature, TH₀ <: Number, TΩₘ <: Number, Tw0 <: Number} <:
    AbstractCosmology{K}
    H₀::TH₀
    Ωₘ::TΩₘ
    curvature::K
    w0::Tw0

    function WCDM(H₀, Ωₘ::Number, k::AbstractCurvature, w0::Number)
        h = _native_H₀(H₀)
        return new{typeof(k), typeof(h), typeof(Ωₘ), typeof(w0)}(h, Ωₘ, k, w0)
    end
end

"""
    W0WaCDM(H₀, Ωₘ, Ωₖ, w0, wa)

w0waCDM (CPL) cosmology with curvature `Ωₖ`: `w(z) = w0 + wa·z/(1+z)`.
[`FlatW0WaCDM`](@ref) is the flat case.
"""
struct W0WaCDM{
    K <: AbstractCurvature,
    TH₀ <: Number,
    TΩₘ <: Number,
    Tw0 <: Number,
    Twa <: Number,
} <:
    AbstractCosmology{K}
    H₀::TH₀
    Ωₘ::TΩₘ
    curvature::K
    w0::Tw0
    wa::Twa

    function W0WaCDM(H₀, Ωₘ::Number, k::AbstractCurvature, w0::Number, wa::Number)
        h = _native_H₀(H₀)
        return new{typeof(k), typeof(h), typeof(Ωₘ), typeof(w0), typeof(wa)}(
            h,
            Ωₘ,
            k,
            w0,
            wa,
        )
    end
end

"""
    FlatLCDM(H₀, Ωₘ)

Flat ΛCDM cosmology, an alias for `LCDM{Flat}`.
"""
const FlatLCDM = LCDM{Flat}

"""
    FlatWCDM(H₀, Ωₘ, w0)

Flat wCDM cosmology, an alias for `WCDM{Flat}`.
"""
const FlatWCDM = WCDM{Flat}

"""
    FlatW0WaCDM(H₀, Ωₘ, w0, wa)

Flat w0waCDM (CPL) cosmology, an alias for `W0WaCDM{Flat}`.
"""
const FlatW0WaCDM = W0WaCDM{Flat}

LCDM{Flat}(H₀, Ωₘ) = LCDM(H₀, Ωₘ, Flat())
WCDM{Flat}(H₀, Ωₘ, w0) = WCDM(H₀, Ωₘ, Flat(), w0)
W0WaCDM{Flat}(H₀, Ωₘ, w0, wa) = W0WaCDM(H₀, Ωₘ, Flat(), w0, wa)

LCDM(H₀, Ωₘ, Ωₖ::Number) = LCDM(H₀, Ωₘ, Curved(Ωₖ))
WCDM(H₀, Ωₘ, Ωₖ::Number, w0) = WCDM(H₀, Ωₘ, Curved(Ωₖ), w0)
W0WaCDM(H₀, Ωₘ, Ωₖ::Number, w0, wa) = W0WaCDM(H₀, Ωₘ, Curved(Ωₖ), w0, wa)

"""    H₀(c) -> Number

Present-day Hubble parameter in km/s/Mpc (a plain number or a quantity)."""
H₀(c::AbstractCosmology) = c.H₀

"""    Ωₘ(c) -> Number

Present-day matter density parameter."""
Ωₘ(c::AbstractCosmology) = c.Ωₘ

"""    Ωₖ(c) -> Number

Present-day curvature density parameter; zero for flat models."""
Ωₖ(c::AbstractCosmology{Flat}) = zero(Ωₘ(c))
Ωₖ(c::AbstractCosmology{<:Curved}) = c.curvature.Ωₖ

Base.broadcastable(c::AbstractCosmology) = Ref(c)

"""
    cosmology(; H₀ = 67.66, Ωₘ = 0.30966, Ωₖ = nothing, w0 = nothing, wa = nothing)

Build a cosmology. The type follows which keywords are given: neither `w0` nor `wa`
→ [`LCDM`](@ref); `w0` only → [`WCDM`](@ref); both → [`W0WaCDM`](@ref). `wa` without `w0`
is an error. Without `Ωₖ` the model is flat ([`FlatLCDM`](@ref), …); with it, even
`Ωₖ = 0`, the model is curved. The defaults are Planck 2018
(TT,TE,EE+lowE+lensing+BAO).

    cosmology(::Type{C}, h::NamedTuple)
    cosmology(h::NamedTuple)

Build from a hyperparameter `NamedTuple`; keys that `C` does not use are ignored (a flat
`C` ignores `Ωₖ`, a curved one requires it). Without `C`, the type is inferred from the
keys: `:wa` → w0waCDM, `:w0` → wCDM, else ΛCDM, curved if `:Ωₖ` is present and flat
otherwise.
"""
function cosmology(; H₀ = 67.66, Ωₘ = 0.30966, Ωₖ = nothing, w0 = nothing, wa = nothing)
    return _cosmology(H₀, Ωₘ, _curvature(Ωₖ), w0, wa)
end

_curvature(::Nothing) = Flat()
_curvature(Ωₖ::Number) = Curved(Ωₖ)

_cosmology(H₀, Ωₘ, k, ::Nothing, ::Nothing) = LCDM(H₀, Ωₘ, k)
_cosmology(H₀, Ωₘ, k, w0::Number, ::Nothing) = WCDM(H₀, Ωₘ, k, w0)
_cosmology(H₀, Ωₘ, k, w0::Number, wa::Number) = W0WaCDM(H₀, Ωₘ, k, w0, wa)
function _cosmology(H₀, Ωₘ, k, ::Nothing, ::Number)
    throw(ArgumentError("`wa` requires `w0` to be given"))
end

# The `NamedTuple` keys that are, in order, the positional arguments of `C`.
_hyperparameters(::Type{C}) where {C <: AbstractCosmology} = fieldnames(C)
_hyperparameters(::Type{<:FlatLCDM}) = (:H₀, :Ωₘ)
_hyperparameters(::Type{<:FlatWCDM}) = (:H₀, :Ωₘ, :w0)
_hyperparameters(::Type{<:FlatW0WaCDM}) = (:H₀, :Ωₘ, :w0, :wa)
_hyperparameters(::Type{<:LCDM}) = (:H₀, :Ωₘ, :Ωₖ)
_hyperparameters(::Type{<:WCDM}) = (:H₀, :Ωₘ, :Ωₖ, :w0)
_hyperparameters(::Type{<:W0WaCDM}) = (:H₀, :Ωₘ, :Ωₖ, :w0, :wa)

function cosmology(::Type{C}, h::NamedTuple) where {C <: AbstractCosmology}
    return C(NamedTuple{_hyperparameters(C)}(h)...)
end

function cosmology(h::NamedTuple)
    curved = :Ωₖ in keys(h)
    :wa in keys(h) && return cosmology(curved ? W0WaCDM : FlatW0WaCDM, h)
    :w0 in keys(h) && return cosmology(curved ? WCDM : FlatWCDM, h)
    return cosmology(curved ? LCDM : FlatLCDM, h)
end

function (::Type{C})(h::NamedTuple) where {C <: AbstractCosmology}
    return cosmology(C, h)
end

"""
    w(c::AbstractCosmology, z) -> Number

Dark-energy equation of state `w(z)`.
"""
w(::LCDM, z) = -one(z)
w(c::WCDM, z) = c.w0
w(c::W0WaCDM, z) = c.w0 + c.wa * z / (1 + z)

# ρ_DE(z) / ρ_DE(0): the closed-form integral of `w` through the Friedmann equation.
_de_density_ratio(::LCDM, z) = one(z)
_de_density_ratio(c::WCDM, z) = (1 + z)^(3 * (1 + c.w0))
function _de_density_ratio(c::W0WaCDM, z)
    return (1 + z)^(3 * (1 + c.w0 + c.wa)) * exp(-3 * c.wa * z / (1 + z))
end

"""
    E(c::AbstractCosmology, z) -> Number

Dimensionless Hubble parameter `E(z) = H(z) / H₀`.
"""
E(c::AbstractCosmology, z::Number) = sqrt(_E²(c, z))

# The Friedmann equation; dark energy closes the budget.
function _E²(c::AbstractCosmology{Flat}, z)
    return Ωₘ(c) * (1 + z)^3 + (1 - Ωₘ(c)) * _de_density_ratio(c, z)
end
function _E²(c::AbstractCosmology{<:Curved}, z)
    ΩDE = 1 - Ωₘ(c) - Ωₖ(c)
    return Ωₘ(c) * (1 + z)^3 + Ωₖ(c) * (1 + z)^2 + ΩDE * _de_density_ratio(c, z)
end

# Integrands of the two cumulative integrals: d(d_c/d_h)/dz and d(t_L H₀)/dz.
_distance_integrand(z, c) = inv(E(c, z))
_lookback_integrand(z, c) = _distance_integrand(z, c) / (1 + z)

"""
    hubble_parameter(c::AbstractCosmology, z) -> Number

Hubble parameter `H(z)` in km/s/Mpc.
"""
hubble_parameter(c::AbstractCosmology, z::Number) = H₀(c) * E(c, z)
