module HubbleIntegralsExt
import Hubble: integrate
using CommonSolve: solve
using Integrals: ChangeOfVariables, IntegralFunction, IntegralProblem
using Integrals.SciMLBase: AbstractIntegralAlgorithm, FullSpecialize

# Identity change of variables. Without it Integrals.jl wraps every tuple domain in
# `transformation_if_inf`, whose `isinf` branching on the (possibly traced) bounds breaks
# Reactant tracing. Our domains are always finite, so we pass them through unchanged.
_identity_transformation(f, domain) = (f, domain)

_finite(alg) = ChangeOfVariables(_identity_transformation, alg)
_finite(alg::ChangeOfVariables) = alg

function integrate(f::F, lo, hi, p, alg::AbstractIntegralAlgorithm; kwargs...) where {F}
    # `FullSpecialize` is essential: the default `AutoSpecialize` wraps the integrand in a
    # type-erased callable, which costs ~4 µs and ~60 allocations per `solve`; specialized,
    # the overhead is ~0.1 µs.
    g = IntegralFunction{false, FullSpecialize}(f, nothing)
    return solve(IntegralProblem(g, (lo, hi), p), _finite(alg); kwargs...).u
end

# Tolerances, e.g. `(QuadGKJL(), (; reltol = 1.0e-12))`.
function integrate(
    f,
    lo,
    hi,
    p,
    (alg, kwargs)::Tuple{AbstractIntegralAlgorithm, NamedTuple},
)
    return integrate(f, lo, hi, p, alg; kwargs...)
end

end
