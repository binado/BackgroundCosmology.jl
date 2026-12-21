# Every integral in the package is a one-dimensional SciML problem,
# `solve(IntegralProblem(g, (lo, hi)), alg)`, so `alg` can be any
# `SciMLBase.AbstractIntegralAlgorithm` from Integrals.jl.

# Identity change of variables. Without it Integrals.jl wraps every tuple domain in
# `transformation_if_inf`, whose `isinf` branching on the (possibly traced) bounds breaks
# Reactant tracing. Our domains are always finite, so we pass them through unchanged.
# TODO: link the upstream Integrals.jl issue once filed (skip the transformation for finite
# bounds, or branch with `ifelse`).
_identity_transformation(f, domain) = (f, domain)

_finite(alg) = ChangeOfVariables(_identity_transformation, alg)
_finite(alg::ChangeOfVariables) = alg

"""
    _integrate(f, lo, hi, method) -> typeof(f(midpoint))

Integral of the smooth scalar function `f` over `[lo, hi]`. Every integral in the package
goes through this function, with the change of variables and the grid structure handled by
the caller. `method` is an Integrals.jl algorithm, or an `(alg, kwargs)` tuple with solver
keywords such as `(QuadGKJL(), (; reltol = 1e-12))`.

The result follows `f`'s output type, so `ForwardDiff.Dual` cosmology parameters propagate;
fixed (non-adaptive) rules do this for free.
"""
function _integrate(f, lo, hi, alg::AbstractIntegralAlgorithm; kwargs...)
    # `FullSpecialize` is essential: the default `AutoSpecialize` wraps the integrand in a
    # type-erased callable, which costs ~4 µs and ~60 allocations per `solve`; specialized,
    # the overhead is ~0.1 µs.
    g = IntegralFunction{false, FullSpecialize}((x, _) -> f(x), nothing)
    return solve(IntegralProblem(g, (lo, hi)), _finite(alg); kwargs...).u
end

# Tolerances, e.g. `(QuadGKJL(), (; reltol = 1.0e-12))`.
function _integrate(f, lo, hi, (alg, kwargs)::Tuple{AbstractIntegralAlgorithm, NamedTuple})
    return _integrate(f, lo, hi, alg; kwargs...)
end

function _integrate(f, lo, hi, method)
    throw(
        ArgumentError(
            "`method` must be an Integrals.jl algorithm (a `SciMLBase.AbstractIntegralAlgorithm` " *
                "such as `Integrals.GaussLegendre(; n = 40)` or `QuadGKJL()`) or an " *
                "`(algorithm, kwargs::NamedTuple)` tuple, got $(typeof(method))"
        )
    )
end

_interval_starts(grid) = vcat(zero.(grid[1:1]), grid[1:(end - 1)])

function _cumulative_integral(f, lo, hi, method)
    intervals = ((a, b) -> _integrate(f, a, b, method)).(lo, hi)
    # Materialize numeric-wrapper arrays before the scan, including on a host grid
    # with traced cosmology parameters (whose intervals can be a Vector of wrappers).
    return cumsum(identity.(intervals))
end

# Defaults, one per integrand (each is pinned against adaptive QuadGK in the tests).
# The grid path matches astrogwb's composite rule (`GAUSS_LEGENDRE_ORDER = 4`: 4 nodes
# per grid interval reach near machine precision for the smooth integrand 1/E(z)). The
# scalar rule covers [0, z] in one shot; order 40 is the smallest order with margin below
# 1e-12 relative error up to z = 20 for ΛCDM and w0waCDM. The age integral is smooth in
# √a, where order 64 is ample.
_gauss_legendre(n) = GaussLegendre(gausslegendre(n)...)
const _GRID_ALG = _gauss_legendre(4)
const _SCALAR_ALG = _gauss_legendre(40)
const _AGE_ALG = _gauss_legendre(64)
