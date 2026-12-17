"""
    CubicHermite()

Interpolate the cumulative integrals with cubic Hermite polynomials using their
analytic derivatives at the grid nodes. This is the default for [`BackgroundSolver`](@ref).
"""
struct CubicHermite end

"""
    LinearInterpolation()

Interpolate the cumulative integrals linearly between grid nodes.
"""
struct LinearInterpolation end

"""
    interpolate(interpolator, z, z₀, z₁, y₀, y₁, m₀, m₁)

Evaluate the interpolant at `z` within one interval `[z₀, z₁]`. Here `y₀` and
`y₁` are the tabulated values and `m₀` and `m₁` are their
derivatives at the endpoints. Define a method on your interpolator type to use
it with [`BackgroundSolver`](@ref).
"""
function interpolate end

function interpolate(::CubicHermite, z, z₀, z₁, y₀, y₁, m₀, m₁)
    h = z₁ - z₀
    t = (z - z₀) / h
    s = 1 - t
    return s^2 * ((1 + 2t) * y₀ + t * h * m₀) +
        t^2 * ((1 + 2s) * y₁ - s * h * m₁)
end

function interpolate(::LinearInterpolation, z, z₀, z₁, y₀, y₁, m₀, m₁)
    t = (z - z₀) / (z₁ - z₀)
    return (1 - t) * y₀ + t * y₁
end

"""
    BackgroundSolver(; integrator = GaussLegendreRule(4), interpolator = CubicHermite())
    BackgroundSolver(integrator, interpolator)

Configuration for [`solve`](@ref). The integrator is passed to [`integrate`](@ref)
for each grid interval. The interpolator reconstructs the dimensionless cumulative
integrals between nodes.
"""
struct BackgroundSolver{I, P}
    integrator::I
    interpolator::P
end

function BackgroundSolver(; integrator = _GRID_RULE, interpolator = CubicHermite())
    return BackgroundSolver(integrator, interpolator)
end

"""
    CosmologySolution

Background quantities tabulated by [`solve`](@ref). Stores the `cosmology`,
its redshift `grid`, the dimensionless `distance_integral` and `lookback_integral`
on that grid, and `age_today` in Gyr.

Distance, volume, and time functions accept the solution as their first argument.
Omit the redshift or pass `sol.grid` to use the stored integral values. A scalar
or vector of redshifts uses the chosen interpolator on `[0, last(sol.grid)]`.
For built-in models, `E`, `hubble_parameter`, and `w` evaluate the underlying
cosmology. Solutions converted with [`background`](@ref) interpolate `1/E`.
"""
struct CosmologySolution{C, G, D, L, A, I, S, P}
    cosmology::C
    grid::G
    distance_integral::D
    lookback_integral::L
    age_today::A
    inv_E::I
    lookback_slopes::S
    interpolator::P
end

Base.broadcastable(sol::CosmologySolution) = Ref(sol)

"""
    background(sol::SymBoltz.CosmologySolution; grid, interpolator = CubicHermite())

Tabulate an existing SymBoltz solution as a standalone [`CosmologySolution`](@ref).
Supply a nonempty, strictly increasing grid of nonnegative redshifts within the
original solution and leave it unmodified. The grid may start above zero.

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

Supply a nonempty, strictly increasing vector or range of nonnegative redshifts.
The solution retains the same grid, so leave it unmodified after solving. If the
first node is positive, integration and interpolation include the origin internally.
"""
function solve(
        c::AbstractCosmology, alg::BackgroundSolver = BackgroundSolver();
        grid::AbstractVector{<:Number}
    )
    lo = _interval_starts(grid)
    distance_integrand = z -> inv(E(c, z))
    lookback_integrand = z -> distance_integrand(z) / (1 + z)
    distance_integral = _cumulative_integral(distance_integrand, lo, grid, alg.integrator)
    lookback_integral = _cumulative_integral(lookback_integrand, lo, grid, alg.integrator)
    inv_E = inv.(E.(c, grid))
    lookback_slopes = inv_E ./ (1 .+ grid)
    return CosmologySolution(
        c, grid, distance_integral, lookback_integral, age(c), inv_E,
        lookback_slopes, alg.interpolator
    )
end

function _sample(sol, values, slopes, z::Number, origin = nothing)
    grid = sol.grid
    0 <= z <= last(grid) || throw(DomainError(z, "redshift must be in [0, $(last(grid))]"))
    i = min(searchsortedlast(grid, z), length(grid) - 1)
    if i == 0
        # The origin is implicit when the first tabulated node is positive.
        z₁, y₁, m₁ = first(grid), first(values), first(slopes)
        iszero(z₁) && return y₁
        y₀, m₀ = isnothing(origin) ? (zero(y₁), one(m₁)) : origin
        return interpolate(sol.interpolator, z, zero(z₁), z₁, y₀, y₁, m₀, m₁)
    end
    return interpolate(
        sol.interpolator, z, grid[i], grid[i + 1], values[i], values[i + 1],
        slopes[i], slopes[i + 1]
    )
end

function _sample(sol, values, slopes, z::AbstractVector{<:Number}, origin = nothing)
    z === sol.grid && return values
    return map(x -> _sample(sol, values, slopes, x, origin), z)
end

H₀(sol::CosmologySolution) = H₀(sol.cosmology)
Ωₘ(sol::CosmologySolution) = Ωₘ(sol.cosmology)

E(sol::CosmologySolution, z = sol.grid) = E.(sol.cosmology, z)
w(sol::CosmologySolution, z = sol.grid) = w.(sol.cosmology, z)
hubble_parameter(sol::CosmologySolution) = hubble_parameter(sol, sol.grid)

function comoving_radial_distance(sol::CosmologySolution, z = sol.grid)
    integral = _sample(sol, sol.distance_integral, sol.inv_E, z)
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
    integral = _sample(sol, sol.lookback_integral, sol.lookback_slopes, z)
    return _hubble_time_gyr(H₀(sol)) .* integral
end

age(sol::CosmologySolution, z = sol.grid) = sol.age_today .- lookback_time(sol, z)
