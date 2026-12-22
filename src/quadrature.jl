# Element-wise checks, which the Reactant extension skips for traced arrays.
function _check_nodes(nodes)
    for (i, x) in pairs(nodes)
        x isa Real && -1 <= x <= 1 ||
            throw(ArgumentError(
                "`nodes` must be real and lie in [-1, 1], got nodes[$i] = $(repr(x))",
            ))
    end
    return nothing
end

function _check_weights(weights)
    # A loose tolerance: this catches rules written for another interval, such as [0, 1],
    # and must accept e.g. `BigFloat` copies of `Float64` data.
    all(x -> x isa Real, weights) && isapprox(sum(weights), 2; rtol = 1.0e-4) ||
        throw(ArgumentError(
            "`weights` must be real and sum to 2, the length of [-1, 1], got $(sum(weights))",
        ))
    return nothing
end

_has_lower_endpoint(nodes) = any(==(-1), nodes)
_rule_vector(v) = copy(v)

function _check_finite_bound(x, side)
    isinf(x) && throw(DomainError(x, "integration $side bound must be finite"))
    return nothing
end

"""
    FixedRule(nodes, weights)

A fixed quadrature rule on `[-1, 1]`. `nodes` and `weights` are non-empty, 1-based real
vectors of equal length, with nodes in `[-1, 1]` and weights summing to 2; anything else
throws an `ArgumentError`. Host vectors are copied on construction; leave the stored
`nodes` and `weights` fields unmodified. An age integral needs an open rule (no node at
`-1`), since its integrand has a removable `0·∞` (evaluating to `NaN`) at the lower
endpoint. The values of traced Reactant arrays are not checked.
"""
struct FixedRule{X <: AbstractVector{<:Number}, W <: AbstractVector{<:Number}}
    nodes::X
    weights::W

    # `Number`, not `Real`: traced Reactant numbers are not `Real`.
    function FixedRule(nodes::X, weights::W) where {X <: AbstractVector{<:Number}, W <:
        AbstractVector{<:Number}}
        Base.require_one_based_indexing(nodes, weights)
        length(nodes) == length(weights) > 0 ||
            throw(ArgumentError(
                "`nodes` and `weights` must be non-empty and of equal length, " *
                    "got $(length(nodes)) and $(length(weights))",
            ))
        _check_nodes(nodes)
        _check_weights(weights)
        nodes_copy = _rule_vector(nodes)
        weights_copy = _rule_vector(weights)
        return new{typeof(nodes_copy), typeof(weights_copy)}(nodes_copy, weights_copy)
    end
end

Base.:(==)(a::FixedRule, b::FixedRule) = a.nodes == b.nodes && a.weights == b.weights
Base.hash(r::FixedRule, h::UInt) = hash(r.weights, hash(r.nodes, hash(:FixedRule, h)))

"""
    GaussLegendreRule(n::Integer) -> FixedRule

Construct a [`FixedRule`](@ref) with `n` Gauss–Legendre nodes and weights. This is a
constructor function returning a `FixedRule`, not a separate type.
"""
function GaussLegendreRule(n::Integer)
    (n isa Bool || n < 1) &&
        throw(ArgumentError(
            "number of Gauss–Legendre nodes `n` must be a positive integer, got $(repr(n))",
        ))
    return FixedRule(gausslegendre(n)...)
end

"""
    integrate(f, lo, hi, p, rule)

Integrate `x -> f(x, p)` over the finite interval `[lo, hi]`, forwarding `p` unchanged to
`f`. Add a method for your own rule type to plug it in. Loading Integrals.jl also adds
methods for `SciMLBase.AbstractIntegralAlgorithm` and `(algorithm, kwargs::NamedTuple)`.
The default [`integrate_cumulative`](@ref) calls `integrate` with a vector-valued integrand
(a [`FixedRule`](@ref) accepts one), so rules that only support scalars should also
specialize that function.
"""
function integrate(f::F, lo, hi, p, rule::FixedRule) where {F}
    _check_finite_bound(lo, "lower")
    _check_finite_bound(hi, "upper")
    half = (hi - lo) / 2
    mid = (hi + lo) / 2
    # Not `dot`, which recurses into the values of a vector-valued integrand.
    # Summed strictly left to right (unlike `sum`) so that equal integrals round equally, as
    # in `lookback_time` at z = 0 under Reactant.
    total = mapfoldl(+, eachindex(rule.nodes, rule.weights)) do i
        rule.weights[i] * f(mid + half * rule.nodes[i], p)
    end
    return half * total
end

function integrate(f, lo, hi, p, alg)
    throw(ArgumentError(
        "unsupported integration rule $(repr(alg)). Use `Hubble.GaussLegendreRule(n)`, " *
            "`Hubble.FixedRule(nodes, weights)` or a rule type with its own " *
            "`Hubble.integrate` method. Integrals.jl algorithms, optionally as " *
            "`(algorithm, kwargs::NamedTuple)`, need `using Integrals`.",
    ))
end

# The age integrand is 0·∞ at its lower limit, which a node at -1 would evaluate. Checked
# on the rule rather than the result, so that nothing branches on traced values.
_check_open(rule) = nothing
function _check_open(rule::FixedRule)
    _has_lower_endpoint(rule.nodes) &&
        throw(ArgumentError(
            "`age_integrator` must be an open rule, but it has a node at -1",
        ))
    return nothing
end

"""
    integrate_cumulative(f, lo, hi, p, rule)

Return the cumulative sum of the integrals of `x -> f(x, p)` over the intervals
`[lo[i], hi[i]]`, where `lo` and `hi` are equal-length vectors of finite interval bounds.
The fallback maps every interval onto `[-1, 1]`, calls [`integrate`](@ref) once with a
vector-valued integrand, and takes `cumsum`; specialize this method for scalar-only rules
or custom vectorized evaluation.
"""
function integrate_cumulative(f::F, lo, hi, p, rule::FixedRule) where {F}
    half = (hi .- lo) ./ 2
    mid = (hi .+ lo) ./ 2
    # Rows correspond to intervals and columns to quadrature nodes.
    values = f.(mid .+ half .* transpose(rule.nodes), Ref(p))
    return cumsum(half .* (values * rule.weights))
end

_interval_starts(grid) = vcat(zero.(grid[1:1]), grid[1:(end - 1)])

# Every interval `[lo[i], hi[i]]` mapped onto t ∈ [-1, 1], as component `i`.
function _interval_integrand(t, (f, lo, hi, p))
    half = (hi .- lo) ./ 2
    return half .* f.((hi .+ lo) ./ 2 .+ half .* t, Ref(p))
end

# Fallback for rules other than `FixedRule`: all intervals are one vector-valued integral,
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
const _GRID_ALG = GaussLegendreRule(4)
const _SCALAR_ALG = GaussLegendreRule(40)
const _AGE_ALG = GaussLegendreRule(64)
