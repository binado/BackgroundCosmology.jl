"""
    FixedRule(nodes, weights)

A fixed quadrature rule on `[-1, 1]`. Supply equal-length vectors of real nodes and
weights. Use an open rule for age integrals to avoid the singular lower endpoint.
"""
struct FixedRule{X, W}
    nodes::X
    weights::W
end

"""
    GaussLegendreRule(n)

Construct a [`FixedRule`](@ref) with `n` Gauss–Legendre nodes and weights.
"""
GaussLegendreRule(n) = FixedRule(gausslegendre(n)...)

"""
    integrate(f, lo, hi, p, rule)

Integrate `x -> f(x, p)` over the finite interval `[lo, hi]`. Extend this method for
custom rules. The default [`integrate_cumulative`](@ref) calls it with a vector-valued
integrand, so rules that only support scalars should also specialize that method.
"""
function integrate(f::F, lo, hi, p, rule::FixedRule) where {F}
    half = (hi - lo) / 2
    mid = (hi + lo) / 2
    return half * dot(rule.weights, (f(mid + half * x, p) for x in rule.nodes))
end

function integrate(f, lo, hi, p, alg)
    throw(ArgumentError("Unsupported integration rule $(typeof(alg))"))
end

"""
    integrate_cumulative(f, lo, hi, p, rule)

Return the cumulative sum of the integrals of `x -> f(x, p)` over the intervals
`[lo[i], hi[i]]`. For a [`FixedRule`](@ref), each row of the integrand matrix
corresponds to one interval and each column to one quadrature node.
"""
function integrate_cumulative(f::F, lo, hi, p, rule::FixedRule) where {F}
    half = (hi .- lo) ./ 2
    mid = (hi .+ lo) ./ 2
    values = f.(mid .+ half .* transpose(rule.nodes), Ref(p))
    return cumsum(half .* (values * rule.weights))
end

_interval_starts(grid) = vcat(zero.(grid[1:1]), grid[1:(end - 1)])

# Every interval `[lo[i], hi[i]]` mapped onto t ∈ [-1, 1], as component `i`.
function _interval_integrand(t, (f, lo, hi, p))
    half = (hi .- lo) ./ 2
    return half .* f.((hi .+ lo) ./ 2 .+ half .* t, Ref(p))
end

# All intervals are one vector-valued integral, which is faster than one solve per interval
# on all but very small grids. The intervals share their evaluation points, so an adaptive
# `alg` refines them together and applies its tolerances to the norm of the vector.
function integrate_cumulative(f::F, lo, hi, p, alg) where {F}
    intervals = integrate(_interval_integrand, -1.0, 1.0, (f, lo, hi, p), alg)
    # Materialize numeric-wrapper arrays before the scan, including on a host grid
    # with traced cosmology parameters (whose intervals can be a Vector of wrappers).
    return cumsum(identity.(intervals))
end

# Defaults, one per integrand (each is pinned against adaptive QuadGK in the tests).
# The grid path matches astrogwb's composite rule (`GAUSS_LEGENDRE_ORDER = 4`: 4 nodes
# per grid interval reach near machine precision for the smooth integrand 1/E(z)). The
# scalar rule covers the whole range in one shot; in the variable 1 - 1/√(1+z) order 40
# stays below 1e-12 relative error up to z = Inf for the tested models. The age integral is
# smooth in √a, where order 64 is ample.
const _GRID_ALG = GaussLegendreRule(4)
const _SCALAR_ALG = GaussLegendreRule(40)
const _AGE_ALG = GaussLegendreRule(64)
