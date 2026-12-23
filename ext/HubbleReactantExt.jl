module HubbleReactantExt

using Hubble
using Reactant: TracedRArray

# A traced grid has no values on the host while Reactant records the computation, so the
# element-wise validation in `_check_grid` (nonempty, finite, nonnegative, strictly
# increasing) cannot run. The caller is responsible for passing a valid grid; an invalid
# one produces unspecified numbers. Host arrays and ranges are still validated.
Hubble._check_grid(grid::TracedRArray{<:Real, 1}) = grid
function Hubble._check_grid(::TracedRArray{T, 1}) where {T}
    throw(ArgumentError("redshift grid must have real elements, got $T"))
end

# Avoid scalar indexing of the traced nodes or weights of a quadrature rule.
const _Traced = TracedRArray{<:Real, 1}

function _traced_sum(f::F, mid, half, p, nodes, weights) where {F}
    return sum(weights .* f.(mid .+ half .* nodes, Ref(p)))
end

function Hubble._weighted_sum(f::F, mid, half, p, nodes::_Traced, weights) where {F}
    return _traced_sum(f, mid, half, p, nodes, weights)
end
function Hubble._weighted_sum(f::F, mid, half, p, nodes, weights::_Traced) where {F}
    return _traced_sum(f, mid, half, p, nodes, weights)
end
function Hubble._weighted_sum(
    f::F,
    mid,
    half,
    p,
    nodes::_Traced,
    weights::_Traced,
) where {F}
    return _traced_sum(f, mid, half, p, nodes, weights)
end

end
