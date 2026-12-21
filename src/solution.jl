"""
    interpolant(method, z, y, dydx) -> itp

Build the interpolant used by [`BackgroundSolver`](@ref) for one cumulative integral.
`method` is the `interpolator` passed to `BackgroundSolver`; dispatch on its type to add
support for an interpolation package or your own scheme. The arguments are:

- `z`: the strictly increasing nodes, starting at `z = 0` (if the grid starts above zero,
  the origin is prepended with value `0` and slope `1`) and with at least two entries.
- `y`: the tabulated integral at the nodes.
- `dydx`: its exact derivative at the nodes, `1/E(z)` for the distance integral and
  `1/((1 + z) E(z))` for the lookback integral. Slope-free schemes may ignore it.

Return a callable `itp(z::Real)`. It is only evaluated on `[0, last(z)]`; the solution
checks the range itself, so `itp` need not extrapolate. It must accept and return
ForwardDiff dual numbers in `z`, `y` and `dydx` for gradients to propagate.

Loading [DataInterpolations.jl](https://github.com/SciML/DataInterpolations.jl) activates
methods for `CubicHermiteSpline` (uses `dydx`; recommended), `PCHIPInterpolation`,
`CubicSpline`, `QuadraticSpline` and `LinearInterpolation`, passed as types, e.g.
`BackgroundSolver(interpolator = CubicHermiteSpline)`. `PCHIPInterpolation` and
`CubicSpline` need at least three nodes, counting the prepended origin.

```julia
struct Linear end
function BackgroundCosmology.interpolant(::Linear, z, y, dydx)
    return x -> begin
        i = clamp(searchsortedlast(z, x), 1, length(z) - 1)
        t = (x - z[i]) / (z[i + 1] - z[i])
        (1 - t) * y[i] + t * y[i + 1]
    end
end
```
"""
function interpolant(method, z, y, dydx)
    throw(
        ArgumentError(
            "no `BackgroundCosmology.interpolant` method for interpolator $(repr(method)). " *
                "Load DataInterpolations.jl (`using DataInterpolations`) and pass one of its " *
                "types, e.g. `BackgroundSolver(interpolator = CubicHermiteSpline)` " *
                "(also PCHIPInterpolation, CubicSpline, QuadraticSpline, LinearInterpolation), " *
                "or add a method `BackgroundCosmology.interpolant(::MyMethod, z, y, dydx)` " *
                "that returns a callable `itp(z)`."
        )
    )
end

"""
    BackgroundSolver(; integrator, age_integrator, interpolator = nothing)
    BackgroundSolver(integrator, age_integrator, interpolator)

Configuration for [`solve`](@ref). `integrator` integrates the two cumulative integrals on
each grid interval (default a fixed 4-node Gauss–Legendre rule); `age_integrator` computes
the age today with [`age`](@ref) (default a fixed 64-node rule). Both are
[Integrals.jl](https://github.com/SciML/Integrals.jl) algorithms, optionally paired with
solver keywords as `(QuadGKJL(), (; reltol = 1e-12))`. The age integrand has a removable
`0·∞` at its lower endpoint, so `age_integrator` must be an open rule (Gauss–Legendre and
Gauss–Kronrod are).

The `interpolator` reconstructs the two dimensionless cumulative integrals, of `1/E` (radial
distance) and of `1/((1+z) E)` (lookback time), between grid nodes through
[`interpolant`](@ref). Everything else is exact at any redshift: `E`, `w`,
`hubble_parameter` and the `1/E` factor of the volume element are evaluated from the
cosmology, and the age today is computed once with [`age`](@ref).

With `interpolator = nothing` (the default) the solution is grid-only: observables accept
no redshift or `sol.grid` itself, and any other redshift throws an `ArgumentError`. To query
between nodes, load DataInterpolations.jl and pass e.g. `interpolator = CubicHermiteSpline`,
which uses the exact derivatives of both integrals; see [`interpolant`](@ref) for the other
supported types and for adding your own.
"""
struct BackgroundSolver{I, A, P}
    integrator::I
    age_integrator::A
    interpolator::P
    # `Core.Typeof` keeps a type such as `CubicHermiteSpline` as `Type{CubicHermiteSpline}`
    # rather than `UnionAll`, so `interpolant` dispatch stays static.
    function BackgroundSolver(integrator, age_integrator, interpolator)
        I, A, P = Core.Typeof(integrator), Core.Typeof(age_integrator), Core.Typeof(interpolator)
        return new{I, A, P}(integrator, age_integrator, interpolator)
    end
end

function BackgroundSolver(;
        integrator = _GRID_ALG, age_integrator = _AGE_ALG, interpolator = nothing
    )
    return BackgroundSolver(integrator, age_integrator, interpolator)
end

"""
    CosmologySolution

Background quantities tabulated by [`solve`](@ref). Stores the `cosmology`,
its redshift `grid`, the dimensionless `distance_integral` and `lookback_integral`
on that grid, `age_today` in Gyr, and `distance_interpolant` and `lookback_interpolant`
(`nothing` for a grid-only solution).

Distance, volume, and time functions accept the solution as their first argument.
Omit the redshift or pass `sol.grid` to use the stored integral values; each call returns a
fresh array. A scalar or vector of other redshifts evaluates the interpolants on
`[0, last(sol.grid)]`; any redshift outside that range (or `NaN`) throws a `DomainError`,
and a grid-only solution throws an `ArgumentError`. The functions `E`, `hubble_parameter`,
and `w` evaluate the underlying cosmology at any redshift.
"""
struct CosmologySolution{C, G, D, L, A, I, P, Q}
    cosmology::C
    grid::G
    distance_integral::D
    lookback_integral::L
    age_today::A
    inv_E::I
    distance_interpolant::P
    lookback_interpolant::Q
end

Base.broadcastable(sol::CosmologySolution) = Ref(sol)

"""
    solve(c::AbstractCosmology, alg::BackgroundSolver = BackgroundSolver(); grid)

Compute a [`CosmologySolution`](@ref) by integrating `1/E(z)` and
`1/((1+z) E(z))` on each interval and taking cumulative sums. The age today is
computed by [`age`](@ref) with `alg.age_integrator`.

Supply a nonempty, strictly increasing vector or range of finite, nonnegative redshifts
(otherwise an `ArgumentError` names the offending node). The solution keeps a reference to
`grid`, so leave it unmodified after solving. If the first node is positive, integration and interpolation include the origin
internally. An `interpolator` without an [`interpolant`](@ref) method throws an
`ArgumentError` here.
"""
function CommonSolve.solve(
        c::AbstractCosmology, alg::BackgroundSolver = BackgroundSolver();
        grid::AbstractVector{<:Number}
    )
    _check_grid(grid)
    lo = _interval_starts(grid)
    distance_integrand = z -> inv(E(c, z))
    lookback_integrand = z -> distance_integrand(z) / (1 + z)
    distance_integral = _cumulative_integral(distance_integrand, lo, grid, alg.integrator)
    lookback_integral = _cumulative_integral(lookback_integrand, lo, grid, alg.integrator)
    inv_E = inv.(E.(c, grid))
    distance_itp = _tabulate(alg.interpolator, grid, distance_integral, inv_E)
    lookback_itp = _tabulate(alg.interpolator, grid, lookback_integral, inv_E ./ (1 .+ grid))
    return CosmologySolution(
        c, grid, distance_integral, lookback_integral, age(c; integrator = alg.age_integrator), inv_E, distance_itp, lookback_itp
    )
end

"""
    _check_grid(grid)

Throw an `ArgumentError` unless `grid` is nonempty, finite, nonnegative and strictly increasing.
"""
function _check_grid(grid)
    isempty(grid) && throw(ArgumentError("redshift grid must be nonempty"))
    for (i, z) in enumerate(grid)
        isfinite(z) || throw(ArgumentError("redshift grid[$i] = $z is not finite"))
        z >= 0 || throw(ArgumentError("redshift grid[$i] = $z is negative"))
        i > 1 && !(z > grid[i - 1]) && throw(
            ArgumentError(
                "redshift grid must be strictly increasing, but grid[$(i - 1)] = " *
                    "$(grid[i - 1]) and grid[$i] = $z"
            )
        )
    end
    return grid
end

# Build the interpolant on the table. Both integrals vanish at z = 0 with slope
# 1/E(0) = 1/((1 + 0) E(0)) = 1, so if the grid starts above zero that origin node is
# prepended and the interpolant covers the whole query range [0, last(grid)].
_tabulate(::Nothing, grid, y, dydx) = nothing

function _tabulate(method, grid, y, dydx)
    z = float.(grid)
    if first(z) > 0
        z = vcat(zero(first(z)), z)
        y = vcat(zero(first(y)), y)
        dydx = vcat(one(first(dydx)), dydx)
    end
    if length(z) == 1
        # Interpolants need two nodes. Only z = 0 is ever queried here, so a duplicate
        # node at z = 1 keeps the type stable without changing any result.
        z = vcat(z, one(first(z)))
        y = vcat(y, y)
        dydx = vcat(dydx, dydx)
    end
    return interpolant(method, z, y, dydx)
end

# This is the only range check; interpolants are never evaluated outside [0, last(grid)].
function _check_query(sol, z)
    return 0 <= z <= last(sol.grid) ||
        throw(DomainError(z, "redshift must be in [0, $(last(sol.grid))]"))
end

_require_interpolant(itp) = itp
function _require_interpolant(::Nothing)
    throw(
        ArgumentError(
            "this solution is grid-only: call observables without a redshift or with " *
                "`sol.grid`. To query other redshifts, solve with an interpolator, e.g. " *
                "`using DataInterpolations; BackgroundSolver(interpolator = CubicHermiteSpline)`."
        )
    )
end

function _sample(sol, itp, values, z::Number)
    itp = _require_interpolant(itp)
    _check_query(sol, z)
    return itp(z)
end

# `z === sol.grid` returns the stored values, which callers never mutate: every
# observable multiplies them by a prefactor, which allocates a fresh array.
function _sample(sol, itp, values, z::AbstractVector{<:Number})
    z === sol.grid && return values
    itp = _require_interpolant(itp)
    foreach(x -> _check_query(sol, x), z)
    return map(itp, z)
end

H₀(sol::CosmologySolution) = H₀(sol.cosmology)
Ωₘ(sol::CosmologySolution) = Ωₘ(sol.cosmology)
hubble_distance(sol::CosmologySolution) = hubble_distance(sol.cosmology)

E(sol::CosmologySolution, z = sol.grid) = E.(sol.cosmology, z)
w(sol::CosmologySolution, z = sol.grid) = w.(sol.cosmology, z)
hubble_parameter(sol::CosmologySolution, z = sol.grid) = H₀(sol) .* E(sol, z)

function comoving_radial_distance(sol::CosmologySolution, z = sol.grid)
    integral = _sample(sol, sol.distance_interpolant, sol.distance_integral, z)
    return hubble_distance(sol) .* integral
end

function comoving_transverse_distance(sol::CosmologySolution, z = sol.grid)
    return comoving_radial_distance(sol, z)
end

function angular_diameter_distance(sol::CosmologySolution, z = sol.grid)
    return comoving_transverse_distance(sol, z) ./ (1 .+ z)
end

function luminosity_distance(sol::CosmologySolution, z = sol.grid)
    return (1 .+ z) .* comoving_transverse_distance(sol, z)
end

function distmod(sol::CosmologySolution, z = sol.grid)
    return 5 .* log10.(luminosity_distance(sol, z)) .+ 25
end

function comoving_volume(sol::CosmologySolution, z = sol.grid)
    return (4π / 3) .* comoving_transverse_distance(sol, z) .^ 3
end

_inv_E(sol, z) = z === sol.grid ? sol.inv_E : inv.(E(sol, z))

function comoving_volume_element(sol::CosmologySolution, z = sol.grid)
    return hubble_distance(sol) .* comoving_transverse_distance(sol, z) .^ 2 .* _inv_E(sol, z)
end

function distance_and_volume_grid(sol::CosmologySolution, z = sol.grid)
    d_h = hubble_distance(sol)
    d_c = comoving_radial_distance(sol, z)
    return _distance_and_volume_grid(z, d_h, d_c, _inv_E(sol, z))
end

function lookback_time(sol::CosmologySolution, z = sol.grid)
    integral = _sample(sol, sol.lookback_interpolant, sol.lookback_integral, z)
    return _hubble_time_gyr(H₀(sol)) .* integral
end

age(sol::CosmologySolution, z = sol.grid) = sol.age_today .- lookback_time(sol, z)
