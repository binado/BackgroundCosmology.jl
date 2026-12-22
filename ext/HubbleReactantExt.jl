module HubbleReactantExt

using Hubble
using Reactant: TracedRArray

# A traced grid has no values on the host while Reactant records the computation, so the
# element-wise validation in `_check_grid` (nonempty, finite, nonnegative, strictly
# increasing) cannot run. The caller is responsible for passing a valid grid; an invalid
# one produces unspecified numbers. Host arrays and ranges are still validated.
Hubble._check_grid(grid::TracedRArray{<:Any, 1}) = grid

# Likewise for the values of a traced `FixedRule`; its lengths are still checked.
Hubble._check_nodes(::TracedRArray{<:Any, 1}) = nothing
Hubble._check_weights(::TracedRArray{<:Any, 1}) = nothing
Hubble._has_lower_endpoint(::TracedRArray{<:Any, 1}) = false

end
