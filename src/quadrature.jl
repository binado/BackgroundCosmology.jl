# Every integral in the package is a one-dimensional SciML problem,
# `solve(IntegralProblem(g, (lo, hi), p), alg)`, so `alg` can be any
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
    _integrate(f, lo, hi, p, alg) -> typeof(f(midpoint, p))

Integral of the smooth scalar function `x -> f(x, p)` over `[lo, hi]`. Every integral in
the package goes through this function, with the change of variables and the grid structure
handled by the caller. `f` is a top-level function and `p` carries its data (usually the
cosmology), as in `IntegralProblem(f, domain, p)`, so no integrand needs a closure. `alg` is
an Integrals.jl algorithm, or an `(alg, kwargs)` tuple with solver keywords such as
`(QuadGKJL(), (; reltol = 1e-12))`.

The result follows `f`'s output type, so `ForwardDiff.Dual` cosmology parameters propagate;
fixed (non-adaptive) rules do this for free.
"""
function _integrate(f::F, lo, hi, p, alg::AbstractIntegralAlgorithm; kwargs...) where {F}
    # `FullSpecialize` is essential: the default `AutoSpecialize` wraps the integrand in a
    # type-erased callable, which costs ~4 µs and ~60 allocations per `solve`; specialized,
    # the overhead is ~0.1 µs.
    g = IntegralFunction{false, FullSpecialize}(f, nothing)
    return solve(IntegralProblem(g, (lo, hi), p), _finite(alg); kwargs...).u
end

# Tolerances, e.g. `(QuadGKJL(), (; reltol = 1.0e-12))`.
function _integrate(f, lo, hi, p, (alg, kwargs)::Tuple{AbstractIntegralAlgorithm, NamedTuple})
    return _integrate(f, lo, hi, p, alg; kwargs...)
end

function _integrate(f, lo, hi, p, alg)
    throw(
        ArgumentError(
            "`alg` must be an Integrals.jl algorithm (a `SciMLBase.AbstractIntegralAlgorithm` " *
                "such as `Integrals.GaussLegendre(; n = 40)` or `QuadGKJL()`) or an " *
                "`(algorithm, kwargs::NamedTuple)` tuple, got $(typeof(alg))"
        )
    )
end

_interval_starts(grid) = vcat(zero.(grid[1:1]), grid[1:(end - 1)])

function _cumulative_integral(f::F, lo, hi, p, alg) where {F}
    intervals = _integrate.(f, lo, hi, Ref(p), Ref(alg))
    # Materialize numeric-wrapper arrays before the scan, including on a host grid
    # with traced cosmology parameters (whose intervals can be a Vector of wrappers).
    return cumsum(identity.(intervals))
end

# Every interval `[lo[i], hi[i]]` mapped onto t ∈ [-1, 1], as component `i`.
function _interval_integrand(t, (f, lo, hi, p))
    half = (hi .- lo) ./ 2
    return half .* f.((hi .+ lo) ./ 2 .+ half .* t, Ref(p))
end

# A fixed Gauss–Legendre rule uses the same nodes on every interval, so all of them are one
# vector-valued integral, which is faster than one solve per interval. Other algorithms stay
# per interval: an adaptive rule would control the error of the vector's norm, not of each
# component.
function _cumulative_integral(f::F, lo, hi, p, alg::GaussLegendre) where {F}
    intervals = _integrate(_interval_integrand, -1.0, 1.0, (f, lo, hi, p), alg)
    return cumsum(identity.(intervals))
end

# Defaults, one per integrand (each is pinned against adaptive QuadGK in the tests).
# The grid path matches astrogwb's composite rule (`GAUSS_LEGENDRE_ORDER = 4`: 4 nodes
# per grid interval reach near machine precision for the smooth integrand 1/E(z)). The
# scalar rule covers the whole range in one shot; in the variable 1 - 1/√(1+z) order 40
# stays below 1e-12 relative error up to z = Inf for the tested models. The age integral is
# smooth in √a, where order 64 is ample.
_gauss_legendre(n) = GaussLegendre(gausslegendre(n)...)
const _GRID_ALG = _gauss_legendre(4)
const _SCALAR_ALG = _gauss_legendre(40)
const _AGE_ALG = _gauss_legendre(64)
