module BackgroundCosmologySymBoltzExt

import BackgroundCosmology as BC
import SymBoltz as SB
using SymBoltz: CosmologySolution

BC.H₀(sol::CosmologySolution) = 100 * sol[sol.prob.M.g.h]

# SymBoltz's redshift inversion takes a vector. Keep scalar calls scalar.
function _at_redshift(sol, var, z)
    return sol(var, sol.prob.M.g.z => z)
end
_at_redshift(sol, var, z::Number) = only(_at_redshift(sol, var, [z]))

BC.E(sol::CosmologySolution, z) = _at_redshift(sol, sol.prob.M.g.H, z)
_radial(sol, z) = _at_redshift(sol, sol.prob.M.χ, z)

function _curvature(sol)
    M = sol.prob.M
    return hasproperty(M, :K) ? sol[M.K.Ω₀] : 0.0
end

function _transverse(χ, Ωk)
    iszero(Ωk) && return χ
    k = sqrt(abs(Ωk))
    return (Ωk > 0 ? sinh(k * χ) : sin(k * χ)) / k
end

function BC.comoving_radial_distance(sol::CosmologySolution, z)
    return BC.hubble_distance(sol) .* _radial(sol, z)
end

function BC.comoving_transverse_distance(sol::CosmologySolution, z)
    return BC.hubble_distance(sol) .* _transverse.(_radial(sol, z), _curvature(sol))
end

# Integrate the comoving shell area in dimensionless radial coordinates.
function _volume(d_h, radial, Ωk)
    volume(χ) = iszero(Ωk) ? χ^3 / 3 :
        BC.integrate(x -> _transverse(x, Ωk)^2, zero(χ), χ, BC._SCALAR_RULE)
    return 4π * d_h^3 .* volume.(radial)
end

function BC.comoving_volume(sol::CosmologySolution, z)
    return _volume(BC.hubble_distance(sol), _radial(sol, z), _curvature(sol))
end

# Resolve redshifts only once for observables that need both χ and H.
function _sample_background(sol, z)
    M = sol.prob.M
    return eachrow(_at_redshift(sol, [M.χ, M.g.H], z))
end

function _geometry(sol, z)
    χ, E = _sample_background(sol, z)
    d_h = BC.hubble_distance(sol)
    return d_h, d_h .* χ, d_h .* _transverse.(χ, _curvature(sol)), inv.(E)
end

function BC.distance_and_volume_grid(sol::CosmologySolution, z::AbstractVector)
    d_h, d_c, d_m, inv_E = _geometry(sol, z)
    return BC._distance_and_volume_grid(z, d_h, d_c, inv_E, d_m)
end

function BC.comoving_volume_element(sol::CosmologySolution, z::AbstractVector)
    d_h, _, d_m, inv_E = _geometry(sol, z)
    return @. d_h * d_m^2 * inv_E
end

# In SymBoltz's conformal time units, dt = a(τ) dτ / H₀.
function _elapsed(sol, lo, hi)
    rule = BC._AGE_RULE
    half = (hi - lo) / 2
    τ = (hi + lo) / 2 .+ half .* rule.nodes
    return half * sum(rule.weights .* sol(sol.prob.M.g.a, τ))
end

function BC.age(sol::CosmologySolution, z)
    τmin = first(SB.timeseries(sol))
    τ = SB.today(sol) .- _radial(sol, z)
    return BC._hubble_time_gyr(BC.H₀(sol)) .* _elapsed.(Ref(sol), τmin, τ)
end

function BC.lookback_time(sol::CosmologySolution, z)
    τ₀ = SB.today(sol)
    return BC._hubble_time_gyr(BC.H₀(sol)) .* _elapsed.(Ref(sol), τ₀ .- _radial(sol, z), τ₀)
end

# Keep only numerical data so a table never needs the symbolic model or ODE solution.
struct TabulatedExpansion{H, K, S, T}
    H₀::H
    Ωk::K
    slopes::S
    slope_today::T
end

const CachedSolution = BC.CosmologySolution{<:TabulatedExpansion}
BC.H₀(c::TabulatedExpansion) = c.H₀

# Differentiate a quadratic through adjacent samples on a possibly uneven grid.
function _slopes(x, y)
    length(x) == 1 && return zero.(y)
    h = diff(x)
    d = diff(y) ./ h
    length(x) == 2 && return [first(d), first(d)]
    correction = diff(d) ./ (h[1:(end - 1)] .+ h[2:end])
    return vcat(
        first(d) - first(h) * first(correction),
        d[1:(end - 1)] .+ h[1:(end - 1)] .* correction,
        last(d) + last(h) * last(correction)
    )
end

function BC.background(sol::CosmologySolution; grid, interpolator = BC.CubicHermite())
    χ, expansion = _sample_background(sol, grid)
    inv_E = inv.(expansion)
    implicit_origin = first(grid) > 0
    slopes = implicit_origin ? _slopes([0; grid], [1; inv_E]) : _slopes(grid, inv_E)
    model = TabulatedExpansion(
        BC.H₀(sol), _curvature(sol), implicit_origin ? slopes[2:end] : slopes, first(slopes)
    )
    τ₀ = SB.today(sol)
    age_today = BC._hubble_time_gyr(model.H₀) * _elapsed(sol, first(SB.timeseries(sol)), τ₀)
    lookback = _elapsed.(Ref(sol), τ₀ .- χ, τ₀)
    return BC.CosmologySolution(
        model, grid, collect(χ), lookback, age_today, inv_E, inv_E ./ (1 .+ grid), interpolator
    )
end

function BC._inv_E(sol::CachedSolution, z)
    c = sol.cosmology
    return BC._sample(sol, sol.inv_E, c.slopes, z, (one(c.slope_today), c.slope_today))
end

BC.E(sol::CachedSolution, z = sol.grid) = inv.(BC._inv_E(sol, z))

function BC._transverse_distance(sol::CachedSolution, d_c)
    Ωk = sol.cosmology.Ωk
    iszero(Ωk) && return d_c
    d_h = BC.hubble_distance(sol)
    return d_h .* _transverse.(d_c ./ d_h, Ωk)
end

function BC.comoving_volume(sol::CachedSolution, z = sol.grid)
    χ = BC._sample(sol, sol.distance_integral, sol.inv_E, z)
    return _volume(BC.hubble_distance(sol), χ, sol.cosmology.Ωk)
end

end
