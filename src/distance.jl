"""
    hubble_distance(c) -> Number

Hubble distance `c / H₀` in Mpc.
"""
hubble_distance(c::AbstractCosmology) = _hubble_distance(H₀(c))

# Dispatches on the type of `H₀`: the units extension adds the quantity method.
_hubble_distance(H₀::Number) = SPEED_OF_LIGHT_KM_S / H₀

# dz′/E(z′) in the variable u = 1 - 1/√(1+z′), so that z′ = u(2 - u)/s² with s = 1 - u.
function _radial_integrand(u, c)
    s = 1 - u
    return 2 / (s^3 * E(c, u * (2 - u) / s^2))
end

"""
    comoving_radial_distance(c, z) -> Number

Line-of-sight comoving distance `d_c(z) = (c/H₀) ∫₀ᶻ dz′/E(z′)` in Mpc.

The integral is taken in `u = 1 - 1/√(1+z′)` over `[0, 1 - 1/√(1+z)]`, which compresses the
high-redshift tail: `z = Inf` gives the particle horizon. That horizon is infinite without
matter (`Ωₘ = 0`), which is not detected: the result at `z = Inf` is then meaningless.

The quadrature is one fixed 40-node Gauss–Legendre rule (no adaptive branching, so
ForwardDiff duals propagate). To choose the algorithm, use [`solve`](@ref) with a
[`BackgroundSolver`](@ref).
"""
function comoving_radial_distance(c::AbstractCosmology, z::Number)
    # u = 1 - s with s = 1/√(1+z′), the variable `age` integrates in. Working in `u` and
    # forming the upper limit with `expm1` keeps full relative accuracy at small `z`.
    u_max = -expm1(-log1p(z) / 2)
    integral = _integrate(_radial_integrand, zero(u_max), u_max, c, _SCALAR_ALG)
    return hubble_distance(c) * integral
end

# S(y) = sinh(√y)/√y, which is sin(√-y)/√-y for y < 0, and V(y) = (S(4y) - 1)/(2y).
# Both are entire functions of y, so curvature of either sign, including Ωₖ = 0, is one
# smooth expression with y = Ωₖ (d_c/d_h)². Near zero they are summed as series, since the
# closed forms cancel. Both branches are always evaluated (`ifelse`, not `if`, so that
# Reactant can trace them), hence the dummy arguments of the unused closed form, which keep
# ForwardDiff duals away from 0/0.
const _SINHC_SERIES = ntuple(k -> 1 / factorial(2k - 1), 9)
const _VOLUME_SERIES = ntuple(k -> 2 / factorial(2k + 1), 9)

function _sinhc(y)
    small = abs(y) < 1
    r = sqrt(ifelse(small, one(y), abs(y)))
    closed = ifelse(y > 0, sinh(r), sin(r)) / r
    return ifelse(small, evalpoly(y, _SINHC_SERIES), closed)
end

function _volume_factor(y)
    x = 4y
    small = abs(x) < 1
    closed = (_sinhc(x) - 1) / (2 * ifelse(small, one(y), y))
    return ifelse(small, evalpoly(x, _VOLUME_SERIES), closed)
end

_curvature_argument(c, d_c) = Ωₖ(c) * (_value(d_c) / _value(hubble_distance(c)))^2

_transverse_distance(::AbstractCosmology{Flat}, d_c) = d_c
function _transverse_distance(c::AbstractCosmology{<:Curved}, d_c)
    return d_c * _sinhc(_curvature_argument(c, d_c))
end

_comoving_volume(::AbstractCosmology{Flat}, d_c) = 4π / 3 * d_c^3
function _comoving_volume(c::AbstractCosmology{<:Curved}, d_c)
    return 4π * d_c^3 * _volume_factor(_curvature_argument(c, d_c))
end

"""
    comoving_transverse_distance(c, z) -> Number

Transverse comoving distance `d_M` in Mpc. For flat models this is the radial distance
`d_c` of [`comoving_radial_distance`](@ref); with curvature it is
`(d_h/√Ωₖ) sinh(√Ωₖ d_c/d_h)` (open) or `(d_h/√-Ωₖ) sin(√-Ωₖ d_c/d_h)` (closed).

In closed models `d_M` decreases beyond the equator and is negative past the antipode,
where [`distmod`](@ref) throws.
"""
function comoving_transverse_distance(c::AbstractCosmology, z::Number)
    return _transverse_distance(c, comoving_radial_distance(c, z))
end

"""
    angular_diameter_distance(c, z) -> Number

Angular-diameter distance `d_M / (1 + z)` in Mpc.
"""
function angular_diameter_distance(c::AbstractCosmology, z::Number)
    return comoving_transverse_distance(c, z) / (1 + z)
end

"""
    luminosity_distance(c, z) -> Number

Luminosity distance `(1 + z) d_M` in Mpc.
"""
function luminosity_distance(c::AbstractCosmology, z::Number)
    return (1 + z) * comoving_transverse_distance(c, z)
end

"""
    distmod(c, z) -> Number

Distance modulus `5 log₁₀(d_L / Mpc) + 25`.
"""
function distmod(c::AbstractCosmology, z::Number)
    return 5 * log10(_value(luminosity_distance(c, z))) + 25
end

"""
    comoving_volume(c, z) -> Number

Full-sky comoving volume out to redshift `z`, in Mpc³: `4π d_c³ / 3` for flat models, and
the volume of the curved three-dimensional ball of radius `d_c` otherwise.
"""
function comoving_volume(c::AbstractCosmology, z::Number)
    return _comoving_volume(c, comoving_radial_distance(c, z))
end

"""
    comoving_volume_element(c, z) -> Number

Comoving volume element **per steradian**, `dV_c/dz/dΩ = (c/H₀) d_M² / E(z)`, in
Mpc³ sr⁻¹ (same convention as Cosmology.jl). Multiply by `4π` for the all-sky value.
"""
function comoving_volume_element(c::AbstractCosmology, z::Number)
    return hubble_distance(c) * comoving_transverse_distance(c, z)^2 / E(c, z)
end
