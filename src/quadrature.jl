"""
    integrate(f, lo, hi, p, rule)

Integrate `x -> f(x, p)` over the finite interval `[lo, hi]`, forwarding `p` unchanged to
`f`.

A fixed rule is any `AbstractQuadratureRule` from
[AbstractQuadratureRules.jl](https://github.com/binado/AbstractQuadratureRules.jl) whose
`measure` is `LebesgueMeasure()`; a weighted rule throws a `MethodError`. Its nodes must
lie on `[-1, 1]`, with weights summing to 2. Neither the rule nor the bounds are checked. An
age integral also needs an open rule (no node at `-1`), since its integrand has a removable
`0·∞` (evaluating to `NaN`) at the lower endpoint.

Add a method for your own rule type to plug in any other scheme. Loading Integrals.jl also
adds methods for `SciMLBase.AbstractIntegralAlgorithm` and
`(algorithm, kwargs::NamedTuple)`. The default [`integrate_cumulative`](@ref) calls
`integrate` with a vector-valued integrand (fixed rules accept one), so rules that only
support scalars should also specialize that function.
"""
function integrate(f::F, lo, hi, p, rule::AbstractQuadratureRule) where {F}
    return _integrate(measure(rule), f, lo, hi, p, rule)
end

# Weights that include a weight function would give a different integral, so only the
# Lebesgue measure has a method.
function _integrate(::LebesgueMeasure, f::F, lo, hi, p, rule) where {F}
    half = (hi - lo) / 2
    mid = (hi + lo) / 2
    nodes, weights = nodes_weights(rule)
    return half * _weighted_sum(f, mid, half, p, nodes, weights)
end

# Not `dot`, which recurses into the values of a vector-valued integrand. Summed strictly
# left to right (unlike `sum`) so that equal integrals round equally, as in `lookback_time`
# at z = 0 under Reactant.
function _weighted_sum(f::F, mid, half, p, nodes, weights) where {F}
    return mapfoldl(+, eachindex(nodes, weights)) do i
        weights[i] * f(mid + half * nodes[i], p)
    end
end

function integrate(f, lo, hi, p, alg)
    throw(ArgumentError(
        "unsupported integration rule $(repr(alg)). Use `Hubble.GaussLegendreRule(n)`, " *
            "another `AbstractQuadratureRule` or a rule type with its own " *
            "`Hubble.integrate` method. Integrals.jl algorithms, optionally as " *
            "`(algorithm, kwargs::NamedTuple)`, need `using Integrals`.",
    ))
end

"""
    integrate_cumulative(f, lo, hi, p, rule)

Return the cumulative sum of the integrals of `x -> f(x, p)` over the intervals
`[lo[i], hi[i]]`, where `lo` and `hi` are equal-length vectors of finite interval bounds.
The fallback maps every interval onto `[-1, 1]`, calls [`integrate`](@ref) once with a
vector-valued integrand, and takes `cumsum`; specialize this method for scalar-only rules
or custom vectorized evaluation.
"""
function integrate_cumulative(f::F, lo, hi, p, rule::AbstractQuadratureRule) where {F}
    return _integrate_cumulative(measure(rule), f, lo, hi, p, rule)
end

function _integrate_cumulative(::LebesgueMeasure, f::F, lo, hi, p, rule) where {F}
    half = (hi .- lo) ./ 2
    mid = (hi .+ lo) ./ 2
    nodes, weights = nodes_weights(rule)
    # Rows correspond to intervals and columns to quadrature nodes.
    values = f.(mid .+ half .* transpose(nodes), Ref(p))
    return cumsum(half .* (values * weights))
end

_interval_starts(grid) = vcat(zero.(grid[1:1]), grid[1:(end - 1)])

# Every interval `[lo[i], hi[i]]` mapped onto t ∈ [-1, 1], as component `i`.
function _interval_integrand(t, (f, lo, hi, p))
    half = (hi .- lo) ./ 2
    return half .* f.((hi .+ lo) ./ 2 .+ half .* t, Ref(p))
end

# Fallback for rules other than an `AbstractQuadratureRule`: all intervals are one vector-valued integral,
# which is faster than one integral per interval on all but very small grids. The intervals
# share their evaluation points, so an adaptive `alg` refines them together and applies its tolerances to the norm of the vector.
function integrate_cumulative(f::F, lo, hi, p, alg) where {F}
    intervals = integrate(_interval_integrand, -1.0, 1.0, (f, lo, hi, p), alg)
    # Materialize numeric-wrapper arrays before the scan, including on a host grid
    # with traced cosmology parameters (whose intervals can be a Vector of wrappers).
    return cumsum(identity.(intervals))
end

# Defaults, one per integrand (each is pinned against adaptive QuadGK in the tests).
# The grid path matches astrogwb's composite rule (`GAUSS_LEGENDRE_ORDER = 4`: 4 nodes
# per grid interval reach near machine precision for the smooth integrand 1/E(z) when the
# spacing is about 0.1; the error grows quickly on coarser grids). The
# scalar rule covers the whole range in one shot; in the variable 1 - 1/√(1+z) order 40
# stays below 1e-12 relative error up to z = Inf for the tested models. The age integral is
# smooth in √a, where order 64 is ample.
_gauss_legendre(n) = GaussLegendreRule(gausslegendre(n)...)
const _GRID_ALG = _gauss_legendre(4)
const _SCALAR_ALG = _gauss_legendre(40)
const _AGE_ALG = _gauss_legendre(64)
