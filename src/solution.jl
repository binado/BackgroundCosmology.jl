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

struct LinearTable{Z, Y}
    z::Z
    y::Y
end

function (itp::LinearTable)(x)
    i = clamp(searchsortedlast(itp.z, x), 1, length(itp.z) - 1)
    t = (x - itp.z[i]) / (itp.z[i + 1] - itp.z[i])
    return (1 - t) * itp.y[i] + t * itp.y[i + 1]
end

Hubble.interpolant(::Linear, z, y, dydx) = LinearTable(z, y)
```
"""
function interpolant(method, z, y, dydx)
    throw(ArgumentError(
        "no `Hubble.interpolant` method for interpolator $(repr(method)). " *
            "Load DataInterpolations.jl (`using DataInterpolations`) and pass one of its " *
            "types, e.g. `BackgroundSolver(interpolator = CubicHermiteSpline)` " *
            "(also PCHIPInterpolation, CubicSpline, QuadraticSpline, LinearInterpolation), " *
            "or add a method `Hubble.interpolant(::MyMethod, z, y, dydx)` " *
            "that returns a callable `itp(z)`.",
    ))
end

"""
    BackgroundSolver(; integrator, age_integrator, interpolator = nothing,
                     distance = true, lookback = true)
    BackgroundSolver(integrator, age_integrator, interpolator)

Configuration for [`solve`](@ref). `integrator` integrates the two cumulative integrals on
each grid interval (default a fixed 4-node Gauss–Legendre rule); `age_integrator` computes
the age today, in the variable of [`age`](@ref) (default a fixed 64-node rule). Both accept
[`Hubble.GaussLegendreRule`](@ref), [`Hubble.FixedRule`](@ref), or any custom rule type
with a [`Hubble.integrate`](@ref) method. Loading
[Integrals.jl](https://github.com/SciML/Integrals.jl) enables its algorithms, optionally
paired with solver keywords as `(QuadGKJL(), (; reltol = 1e-12))`. The age integrand has a
removable `0·∞` at its lower endpoint, so `age_integrator` must be an open rule
(Gauss–Legendre and Gauss–Kronrod are). A host `FixedRule` (or `Integrals.GaussLegendre`
when Integrals.jl is loaded) with a node at `-1` is rejected; traced Reactant rules skip
value checks, and other closed rules may return `NaN` or fail.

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

`distance = false` or `lookback = false` skips that cumulative integral (and its
interpolant) when you will not query it. Without `distance`, the distance and volume
functions throw an `ArgumentError`; without `lookback`, so do [`lookback_time`](@ref) and
[`age`](@ref). `E`, `w`, `hubble_parameter` and the solution's `age_today` are always
available.
"""
struct BackgroundSolver{I, A, P, D, L}
    integrator::I
    age_integrator::A
    interpolator::P
    # `Core.Typeof` keeps a type such as `CubicHermiteSpline` as `Type{CubicHermiteSpline}`
    # rather than `UnionAll`, so `interpolant` dispatch stays static.
    # `distance` and `lookback` are type parameters so that `solve` stays type stable.
    function BackgroundSolver(
        integrator,
        age_integrator,
        interpolator,
        ::Val{D} = Val(true),
        ::Val{L} = Val(true),
    ) where {D, L}
        D isa Bool && L isa Bool ||
            throw(ArgumentError("`distance` and `lookback` flags must be Bool"))
        _check_open(age_integrator)
        I, A, P = Core.Typeof(integrator),
            Core.Typeof(age_integrator),
            Core.Typeof(interpolator)
        return new{I, A, P, D, L}(integrator, age_integrator, interpolator)
    end
end

function BackgroundSolver(;
    integrator = _GRID_ALG,
    age_integrator = _AGE_ALG,
    interpolator = nothing,
    distance::Bool = true,
    lookback::Bool = true,
)
    return BackgroundSolver(
        integrator,
        age_integrator,
        interpolator,
        Val(distance),
        Val(lookback),
    )
end

"""
    CosmologySolution

Background quantities tabulated by [`solve`](@ref). Stores the `cosmology`,
its redshift `grid`, the dimensionless `distance_integral` and `lookback_integral`
on that grid, `age_today` in Gyr, and `distance_interpolant` and `lookback_interpolant`
(`nothing` for a grid-only solution). An integral disabled in the [`BackgroundSolver`](@ref)
is `nothing`, as is its interpolant.

Distance, volume, and time functions accept the solution as their first argument.
[`hubble_time`](@ref) uses only the solution's cosmology.
[`redshift_at_lookback_time`](@ref) does not use the tables, so it is not limited to the grid.
It reuses `age_today` instead of integrating the age again, which makes repeated inversions
much cheaper than with the cosmology. Its root solve uses the default age quadrature, so an
inaccurate `age_integrator` gives wrong redshifts or a failure to converge at small
lookback times.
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
computed with `alg.age_integrator`, as in [`age`](@ref).

Supply a nonempty, strictly increasing vector or range of finite, nonnegative redshifts
(otherwise an `ArgumentError` names the offending node). The solution keeps a reference to
`grid`, so leave it unmodified after solving. If the first node is positive, integration and interpolation include the origin
internally. An `interpolator` without an [`interpolant`](@ref) method throws an
`ArgumentError` here.
"""
function CommonSolve.solve(
    c::AbstractCosmology,
    alg::BackgroundSolver{I, A, P, D, L} = BackgroundSolver();
    grid::AbstractVector{<:Number},
) where {I, A, P, D, L}
    _check_grid(grid)
    _check_open(alg.age_integrator)
    lo = _interval_starts(grid)
    distance_integral = _optional_integral(
        Val(D),
        _distance_integrand,
        lo,
        grid,
        c,
        alg.integrator,
    )
    lookback_integral = _optional_integral(
        Val(L),
        _lookback_integrand,
        lo,
        grid,
        c,
        alg.integrator,
    )
    inv_E = inv.(E.(c, grid))
    distance_itp = _tabulate(alg.interpolator, grid, distance_integral, inv_E)
    lookback_itp = _tabulate(
        alg.interpolator,
        grid,
        lookback_integral,
        inv_E ./ (1 .+ grid),
    )
    return CosmologySolution(
        c,
        grid,
        distance_integral,
        lookback_integral,
        _age(c, 0, alg.age_integrator),
        inv_E,
        distance_itp,
        lookback_itp,
    )
end

_optional_integral(::Val{true}, f, lo, hi, p, alg) = integrate_cumulative(f, lo, hi, p, alg)
_optional_integral(::Val{false}, f, lo, hi, p, alg) = nothing

"""
    _check_grid(grid)

Throw an `ArgumentError` unless `grid` is nonempty, finite, nonnegative and strictly increasing.
"""
function _check_grid(grid)
    isempty(grid) && throw(ArgumentError("redshift grid must be nonempty"))
    for (i, z) in enumerate(grid)
        isfinite(z) || throw(ArgumentError("redshift grid[$i] = $z is not finite"))
        z >= 0 || throw(ArgumentError("redshift grid[$i] = $z is negative"))
        i > 1 &&
            !(z > grid[i - 1]) &&
            throw(ArgumentError(
                "redshift grid must be strictly increasing, but grid[$(i - 1)] = " *
                    "$(grid[i - 1]) and grid[$i] = $z",
            ))
    end
    return grid
end

# Build the interpolant on the table. Both integrals vanish at z = 0 with slope
# 1/E(0) = 1/((1 + 0) E(0)) = 1, so if the grid starts above zero that origin node is
# prepended and the interpolant covers the whole query range [0, last(grid)].
_tabulate(::Nothing, grid, y, dydx) = nothing
_tabulate(::Nothing, grid, ::Nothing, dydx) = nothing
_tabulate(method, grid, ::Nothing, dydx) = nothing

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

_require_integral(values, name) = values
function _require_integral(::Nothing, name)
    throw(ArgumentError(
        "this solution has no $name integral: solve with `BackgroundSolver($name = true)`",
    ))
end

_require_interpolant(itp) = itp
function _require_interpolant(::Nothing)
    throw(ArgumentError(
        "this solution is grid-only: call observables without a redshift or with " *
            "`sol.grid`. To query other redshifts, solve with an interpolator, e.g. " *
            "`using DataInterpolations; BackgroundSolver(interpolator = CubicHermiteSpline)`.",
    ))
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
    foreach(Base.Fix1(_check_query, sol), z)
    return map(itp, z)
end

H₀(sol::CosmologySolution) = H₀(sol.cosmology)
Ωₘ(sol::CosmologySolution) = Ωₘ(sol.cosmology)
Ωₖ(sol::CosmologySolution) = Ωₖ(sol.cosmology)
hubble_distance(sol::CosmologySolution) = hubble_distance(sol.cosmology)
hubble_time(sol::CosmologySolution) = hubble_time(sol.cosmology)

function redshift_at_lookback_time(
    sol::CosmologySolution,
    t::Union{Number, UnionAbstractQuantity},
)
    t = _checked_lookback_time(t)
    return _invert_age(ustrip(sol.cosmology), t, _time_gyr(sol.age_today))
end

E(sol::CosmologySolution, z = sol.grid) = E.(sol.cosmology, z)
w(sol::CosmologySolution, z = sol.grid) = w.(sol.cosmology, z)
hubble_parameter(sol::CosmologySolution, z = sol.grid) = H₀(sol) .* E(sol, z)

function comoving_radial_distance(sol::CosmologySolution, z = sol.grid)
    values = _require_integral(sol.distance_integral, :distance)
    integral = _sample(sol, sol.distance_interpolant, values, z)
    return hubble_distance(sol) .* integral
end

function comoving_transverse_distance(sol::CosmologySolution, z = sol.grid)
    return _transverse_distance.(sol.cosmology, comoving_radial_distance(sol, z))
end

function angular_diameter_distance(sol::CosmologySolution, z = sol.grid)
    return comoving_transverse_distance(sol, z) ./ (1 .+ z)
end

function luminosity_distance(sol::CosmologySolution, z = sol.grid)
    return (1 .+ z) .* comoving_transverse_distance(sol, z)
end

function distmod(sol::CosmologySolution, z = sol.grid)
    return 5 .* log10.(ustrip.(luminosity_distance(sol, z))) .+ 25
end

function comoving_volume(sol::CosmologySolution, z = sol.grid)
    return _comoving_volume.(sol.cosmology, comoving_radial_distance(sol, z))
end

_inv_E(sol, z) = z === sol.grid ? sol.inv_E : inv.(E(sol, z))

function comoving_volume_element(sol::CosmologySolution, z = sol.grid)
    return hubble_distance(sol) .* comoving_transverse_distance(sol, z).^2 .* _inv_E(sol, z)
end

function lookback_time(sol::CosmologySolution, z = sol.grid)
    values = _require_integral(sol.lookback_integral, :lookback)
    integral = _sample(sol, sol.lookback_interpolant, values, z)
    return _hubble_time_gyr(H₀(sol)) .* integral
end

age(sol::CosmologySolution, z = sol.grid) = sol.age_today .- lookback_time(sol, z)
