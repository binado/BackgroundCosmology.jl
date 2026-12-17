module BackgroundCosmologyReactantExt

using BackgroundCosmology
using Reactant: TracedRArray

# A traced grid has no values on the host while Reactant records the computation, so the
# element-wise validation in `_check_grid` (nonempty, finite, nonnegative, strictly
# increasing) cannot run. The caller is responsible for passing a valid grid; an invalid
# one produces unspecified numbers. Host arrays and ranges are still validated.
BackgroundCosmology._check_grid(grid::TracedRArray{<:Any, 1}) = grid

end
