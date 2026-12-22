module HubbleIntegralsExt
import Hubble: _check_finite_bound, _check_open, _has_lower_endpoint, integrate
using CommonSolve: solve
using Integrals: ChangeOfVariables, GaussLegendre, IntegralFunction, IntegralProblem
using Integrals.SciMLBase: AbstractIntegralAlgorithm, FullSpecialize, successful_retcode

# Identity change of variables. Without it Integrals.jl wraps every tuple domain in
# `transformation_if_inf`, whose `isinf` branching on the (possibly traced) bounds breaks
# Reactant tracing. Our domains are always finite, so we pass them through unchanged.
_identity_transformation(f, domain) = (f, domain)

_finite(alg) = ChangeOfVariables(_identity_transformation, alg)
_finite(alg::ChangeOfVariables) = alg

function integrate(f::F, lo, hi, p, alg::AbstractIntegralAlgorithm; kwargs...) where {F}
    _check_finite_bound(lo, "lower")
    _check_finite_bound(hi, "upper")
    # `FullSpecialize` is essential: the default `AutoSpecialize` wraps the integrand in a
    # type-erased callable, which costs ~4 µs and ~60 allocations per `solve`; specialized,
    # the overhead is ~0.1 µs.
    g = IntegralFunction{false, FullSpecialize}(f, nothing)
    sol = solve(IntegralProblem(g, (lo, hi), p), _finite(alg); kwargs...)
    successful_retcode(sol) ||
        error(
            "integration with $(repr(alg)) over [$lo, $hi] failed with retcode $(sol.retcode)",
        )
    return sol.u
end

# Solver keywords such as tolerances, e.g. `(QuadGKJL(), (; reltol = 1.0e-12))`.
function integrate(
    f::F,
    lo,
    hi,
    p,
    (alg, kwargs)::Tuple{AbstractIntegralAlgorithm, NamedTuple},
) where {F}
    return integrate(f, lo, hi, p, alg; kwargs...)
end

function _check_open(rule::GaussLegendre)
    _has_lower_endpoint(rule.nodes) &&
        throw(ArgumentError(
            "`age_integrator` must be an open rule, but it has a node at -1",
        ))
    return nothing
end

_check_open((alg, _)::Tuple{AbstractIntegralAlgorithm, NamedTuple}) = _check_open(alg)

end
