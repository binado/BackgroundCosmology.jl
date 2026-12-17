"""
    BackgroundSolver(; integrator = GaussLegendreRule(4), interpolator = hermite_interpolator)
    BackgroundSolver(integrator, interpolator)

Configuration for [`solve`](@ref). The integrator is passed to [`integrate`](@ref)
for each grid interval. The interpolator reconstructs the dimensionless cumulative
integrals between nodes.

`interpolator` is a function `(z, y, dydx) -> itp` that receives the nodes `z`, the
tabulated values `y` and their exact derivatives `dydx` (`1/E` for the distance integral,
`1/((1+z) E)` for the lookback integral), and returns a callable `itp(z)`. If the grid
starts above zero, the origin `z = 0` (`y = 0`, `dydx = 1`) is prepended to the table, so
the callable is only evaluated on `[0, last(grid)]` and never extrapolates.

The default, [`hermite_interpolator`](@ref), builds a
`DataInterpolations.CubicHermiteSpline` from the exact derivatives. Interpolators that
ignore the derivatives work too, for example [`pchip_interpolator`](@ref),
`(z, y, _) -> DataInterpolations.CubicSpline(y, z)` (at least three nodes) or
`(z, y, _) -> DataInterpolations.LinearInterpolation(y, z)`. Interpolants should not extrapolate; the solution checks the query range itself.
"""
struct BackgroundSolver{I, P}
    integrator::I
    interpolator::P
end

"""
    hermite_interpolator(z, y, dydx)

Default interpolator of [`BackgroundSolver`](@ref): the cubic Hermite spline through the
values `y` and exact derivatives `dydx` at the nodes `z` (`DataInterpolations.CubicHermiteSpline`).
"""
hermite_interpolator(z, y, dydx) = DataInterpolations.CubicHermiteSpline(dydx, y, z)

"""
    pchip_interpolator(z, y, dydx)

Default interpolator for `1/E` of a SymBoltz solution, whose derivatives are not known:
the monotone piecewise cubic Hermite interpolant (`DataInterpolations.PCHIPInterpolation`)
through the values `y`, ignoring `dydx`. It is local, never overshoots the data, and
on a smooth `1/E` it was more accurate than `CubicSpline` on fine grids (about `1e-7`
versus `1e-6` at 201 nodes on `[0, 2]`). With fewer than three nodes, which PCHIP does not
support, it falls back to linear interpolation.
"""
function pchip_interpolator(z, y, _)
    return length(z) < 3 ? DataInterpolations.LinearInterpolation(y, z) :
        DataInterpolations.PCHIPInterpolation(y, z)
end

function BackgroundSolver(; integrator = _GRID_RULE, interpolator = hermite_interpolator)
    return BackgroundSolver(integrator, interpolator)
end

"""
    CosmologySolution

Background quantities tabulated by [`solve`](@ref). Stores the `cosmology`,
its redshift `grid`, the dimensionless `distance_integral` and `lookback_integral`
on that grid, and `age_today` in Gyr, together with one interpolant for each integral.

Distance, volume, and time functions accept the solution as their first argument.
Omit the redshift or pass `sol.grid` to use the stored integral values. A scalar
or vector of redshifts uses the chosen interpolator on `[0, last(sol.grid)]`; any
redshift outside that range (or `NaN`) throws a `DomainError`.
For built-in models, `E`, `hubble_parameter`, and `w` evaluate the underlying
cosmology. Solutions converted with [`background`](@ref) interpolate `1/E`.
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
    background(
        sol::SymBoltz.CosmologySolution; grid,
        interpolator = hermite_interpolator, inv_E_interpolator = pchip_interpolator
    )

Tabulate an existing SymBoltz solution as a standalone [`CosmologySolution`](@ref).
Supply a nonempty, strictly increasing grid of finite, nonnegative redshifts within the
original solution. The grid is copied and may start above zero. `interpolator` is used for
the radial distance and lookback integrals (see [`BackgroundSolver`](@ref); their derivatives
are known at the nodes) and `inv_E_interpolator` for `1/E`, whose derivatives are not.

Redshift inversion and cosmic time integration happen during conversion.
Subsequent queries use the stored radial distance, lookback time and inverse
expansion rate on `[0, last(grid)]`. The result preserves spatial curvature.
Model-specific parameters such as `Ωₘ` and `w` are not part of the table.
"""
function background end

"""
    solve(c::AbstractCosmology, alg::BackgroundSolver = BackgroundSolver(); grid)

Compute a [`CosmologySolution`](@ref) by integrating `1/E(z)` and
`1/((1+z) E(z))` on each interval and taking cumulative sums. The age today is
computed by [`age`](@ref) with its own default quadrature rule.

Supply a nonempty, strictly increasing vector or range of finite, nonnegative redshifts
(otherwise an `ArgumentError` names the offending node). The solution stores a copy of the
grid. If the first node is positive, integration and interpolation include the origin
internally.
"""
function solve(
        c::AbstractCosmology, alg::BackgroundSolver = BackgroundSolver();
        grid::AbstractVector{<:Number}
    )
    _check_grid(grid)
    grid = copy(grid)
    lo = _interval_starts(grid)
    distance_integrand = z -> inv(E(c, z))
    lookback_integrand = z -> distance_integrand(z) / (1 + z)
    distance_integral = _cumulative_integral(distance_integrand, lo, grid, alg.integrator)
    lookback_integral = _cumulative_integral(lookback_integrand, lo, grid, alg.integrator)
    inv_E = inv.(E.(c, grid))
    distance_itp = _tabulate(alg.interpolator, grid, distance_integral, inv_E)
    lookback_itp = _tabulate(alg.interpolator, grid, lookback_integral, inv_E ./ (1 .+ grid))
    return CosmologySolution(
        c, grid, distance_integral, lookback_integral, age(c), inv_E, distance_itp, lookback_itp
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

# Build `interpolator(z, y, dydx)` on the table. If the grid starts above zero, the origin is
# prepended explicitly (`origin = (y(0), dydx(0))`), so queries never need a special case.
# `dydx = nothing` means the derivatives are unknown (only for slope-free interpolators).
function _tabulate(interpolator, grid, y, dydx, origin = (zero(first(y)), one(first(y))))
    z = float.(grid)
    if first(z) > 0
        z = vcat(zero(first(z)), z)
        y = vcat(origin[1], y)
        dydx = isnothing(dydx) ? nothing : vcat(origin[2], dydx)
    end
    if length(z) == 1
        # Interpolators need two nodes. Only z = 0 is ever queried here, so a duplicate
        # node at z = 1 keeps the type stable without changing any result.
        z = vcat(z, one(first(z)))
        y = vcat(y, y)
        dydx = isnothing(dydx) ? nothing : vcat(dydx, dydx)
    end
    return interpolator(z, y, dydx)
end

# Evaluate `itp` on the validated range [0, last(grid)]. This is the only range check;
# the interpolants themselves never extrapolate.
function _check_query(sol, z)
    return 0 <= z <= last(sol.grid) ||
        throw(DomainError(z, "redshift must be in [0, $(last(sol.grid))]"))
end

function _sample(sol, itp, values, z::Number)
    _check_query(sol, z)
    return itp(z)
end

# `z === sol.grid` returns the stored values, which callers never mutate: every
# observable multiplies them by a prefactor, which allocates a fresh array.
function _sample(sol, itp, values, z::AbstractVector{<:Number})
    z === sol.grid && return values
    foreach(x -> _check_query(sol, x), z)
    return map(itp, z)
end

H₀(sol::CosmologySolution) = H₀(sol.cosmology)
Ωₘ(sol::CosmologySolution) = Ωₘ(sol.cosmology)

E(sol::CosmologySolution, z = sol.grid) = E.(sol.cosmology, z)
w(sol::CosmologySolution, z = sol.grid) = w.(sol.cosmology, z)
hubble_parameter(sol::CosmologySolution) = hubble_parameter(sol, sol.grid)

function comoving_radial_distance(sol::CosmologySolution, z = sol.grid)
    integral = _sample(sol, sol.distance_interpolant, sol.distance_integral, z)
    return hubble_distance(sol) .* integral
end

_transverse_distance(sol::CosmologySolution, d_c) = d_c

function comoving_transverse_distance(sol::CosmologySolution, z = sol.grid)
    return _transverse_distance(sol, comoving_radial_distance(sol, z))
end

angular_diameter_distance(sol::CosmologySolution) = angular_diameter_distance(sol, sol.grid)
luminosity_distance(sol::CosmologySolution) = luminosity_distance(sol, sol.grid)
distmod(sol::CosmologySolution) = distmod(sol, sol.grid)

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
    return _distance_and_volume_grid(z, d_h, d_c, _inv_E(sol, z), _transverse_distance(sol, d_c))
end

function lookback_time(sol::CosmologySolution, z = sol.grid)
    integral = _sample(sol, sol.lookback_interpolant, sol.lookback_integral, z)
    return _hubble_time_gyr(H₀(sol)) .* integral
end

age(sol::CosmologySolution, z = sol.grid) = sol.age_today .- lookback_time(sol, z)
