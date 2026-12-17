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
struct TabulatedExpansion{H, K, I}
    H₀::H
    Ωk::K
    inv_E_interpolant::I
end

const CachedSolution = BC.CosmologySolution{<:TabulatedExpansion}
BC.H₀(c::TabulatedExpansion) = c.H₀

function BC.background(
        sol::CosmologySolution; grid,
        interpolator = BC.hermite_interpolator, inv_E_interpolator = BC.pchip_interpolator
    )
    BC._check_grid(grid)
    grid = copy(grid)
    χ, expansion = _sample_background(sol, grid)
    inv_E = inv.(expansion)
    # 1/E has no analytic slopes here: the origin is 1/E(0) = 1 and the interpolator gets `nothing`.
    inv_E_itp = BC._tabulate(inv_E_interpolator, grid, inv_E, nothing, (one(first(inv_E)), nothing))
    model = TabulatedExpansion(BC.H₀(sol), _curvature(sol), inv_E_itp)
    τ₀ = SB.today(sol)
    age_today = BC._hubble_time_gyr(model.H₀) * _elapsed(sol, first(SB.timeseries(sol)), τ₀)
    distance = collect(χ)
    lookback = _elapsed.(Ref(sol), τ₀ .- χ, τ₀)
    # The integrands are the slopes: d(χ)/dz = 1/E and d(lookback)/dz = 1/((1+z) E).
    distance_itp = BC._tabulate(interpolator, grid, distance, inv_E)
    lookback_itp = BC._tabulate(interpolator, grid, lookback, inv_E ./ (1 .+ grid))
    return BC.CosmologySolution(
        model, grid, distance, lookback, age_today, inv_E, distance_itp, lookback_itp
    )
end

function BC._inv_E(sol::CachedSolution, z)
    return BC._sample(sol, sol.cosmology.inv_E_interpolant, sol.inv_E, z)
end

BC.E(sol::CachedSolution, z = sol.grid) = inv.(BC._inv_E(sol, z))

function BC._transverse_distance(sol::CachedSolution, d_c)
    Ωk = sol.cosmology.Ωk
    iszero(Ωk) && return d_c
    d_h = BC.hubble_distance(sol)
    return d_h .* _transverse.(d_c ./ d_h, Ωk)
end

function BC.comoving_volume(sol::CachedSolution, z = sol.grid)
    χ = BC._sample(sol, sol.distance_interpolant, sol.distance_integral, z)
    return _volume(BC.hubble_distance(sol), χ, sol.cosmology.Ωk)
end

end
