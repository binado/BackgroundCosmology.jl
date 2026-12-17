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
function BC.comoving_volume(sol::CosmologySolution, z)
    Ωk = _curvature(sol)
    volume(χ) = iszero(Ωk) ? χ^3 / 3 :
        BC.integrate(x -> _transverse(x, Ωk)^2, zero(χ), χ, BC._SCALAR_RULE)
    return 4π * BC.hubble_distance(sol)^3 .* volume.(_radial(sol, z))
end

# Resolve redshifts only once for observables that need both χ and H.
function _geometry(sol, z)
    M = sol.prob.M
    χ, E = eachrow(_at_redshift(sol, [M.χ, M.g.H], z))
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

end
