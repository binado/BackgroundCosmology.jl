module HubbleReactantExt

using Hubble
using Reactant: TracedRArray, TracedRNumber

# A traced grid has no values on the host while Reactant records the computation, so the
# element-wise validation in `_check_grid` (nonempty, finite, nonnegative, strictly
# increasing) cannot run. The caller is responsible for passing a valid grid; an invalid
# one produces unspecified numbers. Host arrays and ranges are still validated.
Hubble._check_grid(grid::TracedRArray{<:Real, 1}) = grid
function Hubble._check_grid(::TracedRArray{T, 1}) where {T}
    throw(ArgumentError("redshift grid must have real elements, got $T"))
end

# Likewise for the values of a traced `FixedRule`; its lengths and 1-based axes are still
# checked, and non-real element types remain rejected.
Hubble._check_nodes(::TracedRArray{<:Real, 1}) = nothing
function Hubble._check_nodes(::TracedRArray{T, 1}) where {T}
    throw(ArgumentError("`nodes` must have real elements, got $T"))
end

Hubble._check_weights(::TracedRArray{<:Real, 1}) = nothing
function Hubble._check_weights(::TracedRArray{T, 1}) where {T}
    throw(ArgumentError("`weights` must have real elements, got $T"))
end

Hubble._has_lower_endpoint(::TracedRArray{<:Real, 1}) = false
Hubble._rule_vector(v::TracedRArray{<:Real, 1}) = v
Hubble._check_finite_bound(::TracedRNumber, _) = nothing

# Avoid scalar indexing of traced `FixedRule` arrays under Reactant.
const _TracedFixedRule = Union{
    Hubble.FixedRule{<:TracedRArray{<:Real, 1}},
    Hubble.FixedRule{<:AbstractVector{<:Number}, <:TracedRArray{<:Real, 1}},
}

function Hubble.integrate(f::F, lo, hi, p, rule::_TracedFixedRule) where {F}
    Hubble._check_finite_bound(lo, "lower")
    Hubble._check_finite_bound(hi, "upper")
    half = (hi - lo) / 2
    mid = (hi + lo) / 2
    return half * sum(rule.weights .* f.(mid .+ half .* rule.nodes, Ref(p)))
end

end
