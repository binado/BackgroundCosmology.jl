using BackgroundCosmology
using ForwardDiff
using Test

# Runs before any test file loads DataInterpolations, so only the package's own interface
# and plain-Julia interpolants are exercised here.

# Piecewise linear interpolation, defined only through `interpolant` dispatch.
struct PlainLinear end
struct PlainLinearInterpolant{Z, Y}
    z::Z
    y::Y
end
function (itp::PlainLinearInterpolant)(x)
    (; z, y) = itp
    i = clamp(searchsortedlast(z, x), 1, length(z) - 1)
    t = (x - z[i]) / (z[i + 1] - z[i])
    return (1 - t) * y[i] + t * y[i + 1]
end
BackgroundCosmology.interpolant(::PlainLinear, z, y, _) = PlainLinearInterpolant(z, y)

# Cubic Hermite interpolation using the exact node derivatives.
struct PlainHermite end
struct PlainHermiteInterpolant{Z, Y, D}
    z::Z
    y::Y
    dydx::D
end
function (itp::PlainHermiteInterpolant)(x)
    (; z, y, dydx) = itp
    i = clamp(searchsortedlast(z, x), 1, length(z) - 1)
    h = z[i + 1] - z[i]
    t = (x - z[i]) / h
    s = 1 - t
    return s^2 * ((1 + 2t) * y[i] + t * h * dydx[i]) +
        t^2 * ((1 + 2s) * y[i + 1] - s * h * dydx[i + 1])
end
function BackgroundCosmology.interpolant(::PlainHermite, z, y, dydx)
    return PlainHermiteInterpolant(z, y, dydx)
end

# Records the tables handed to `interpolant`.
struct Recorder
    tables::Vector{Any}
end
function BackgroundCosmology.interpolant(r::Recorder, z, y, dydx)
    push!(r.tables, (; z, y, dydx))
    return PlainLinearInterpolant(z, y)
end

const INTEGRAL_OBSERVABLES = (
    comoving_radial_distance,
    comoving_transverse_distance,
    angular_diameter_distance,
    luminosity_distance,
    distmod,
    comoving_volume,
    comoving_volume_element,
    age,
    lookback_time,
)
const EXACT_OBSERVABLES = (E, hubble_parameter, w)

function thrown(f)
    try
        f()
    catch e
        return e
    end
    return nothing
end

@testset "interpolant interface" begin
    @test Base.get_extension(
        BackgroundCosmology,
        :BackgroundCosmologyDataInterpolationsExt,
    ) ===
        nothing
    c = FlatW0WaCDM(67.0, 0.315, -0.9, 0.2)
    grid = range(0.0, 3.0; length = 301)

    @testset "grid-only solution" begin
        sol = @inferred solve(c; grid)
        @test sol.distance_interpolant === nothing
        @test sol.lookback_interpolant === nothing
        @test BackgroundSolver().interpolator === nothing
        for f in (INTEGRAL_OBSERVABLES..., EXACT_OBSERVABLES...)
            @test f(sol) == f(sol, sol.grid)
            @test all(isapprox.(f(sol), f.(c, grid); rtol = 1.0e-10, atol = 1.0e-13))
        end
        for f in INTEGRAL_OBSERVABLES, z in (
                0.5,
                0.0,
                collect(grid),
                [0.5],
                -1.0,
                [0.5, 9.0],
            )
            @test_throws ArgumentError f(sol, z)
        end
        # The solution keeps the caller's grid, so passing that same array back selects the
        # stored values; an equal copy does not.
        zv = collect(grid)
        solv = solve(c; grid = zv)
        @test solv.grid === zv
        for f in INTEGRAL_OBSERVABLES
            @test f(solv, zv) == f(solv)
            @test_throws ArgumentError f(solv, copy(zv))
        end
        err = thrown(() -> luminosity_distance(sol, 0.5))
        @test occursin("CubicHermiteSpline", err.msg)
        @test occursin("DataInterpolations", err.msg)
        # E, w and H are exact from the cosmology at any redshift.
        for f in EXACT_OBSERVABLES
            @test f(sol, 0.37) == f(c, 0.37)
            @test f(sol, [0.37, 5.0]) == f.(c, [0.37, 5.0])
        end
    end

    @testset "unsupported interpolator" begin
        @test_throws ArgumentError solve(c, BackgroundSolver(; interpolator = :cubic); grid)
        err = thrown(() -> solve(c, BackgroundSolver(; interpolator = :cubic); grid))
        @test occursin(":cubic", err.msg)
        @test occursin("DataInterpolations", err.msg)
        @test occursin("BackgroundCosmology.interpolant", err.msg)
    end

    @testset "contract" begin
        nodes = [0.2, 0.5, 1.0, 2.0]
        rec = Recorder(Any[])
        solve(c, BackgroundSolver(; interpolator = rec); grid = nodes)
        @test length(rec.tables) == 2
        distance, lookback = rec.tables
        for t in rec.tables
            # The origin is prepended with value 0 and slope 1.
            @test t.z == [0.0; nodes]
            @test first(t.y) == 0
            @test first(t.dydx) == 1
        end
        @test distance.dydx[2:end] ≈ inv.(E.(c, nodes)) rtol = 1.0e-15
        @test lookback.dydx[2:end] ≈ inv.(E.(c, nodes) .* (1 .+ nodes)) rtol = 1.0e-15
        # A single node at zero is padded to two nodes.
        rec = Recorder(Any[])
        solve(c, BackgroundSolver(; interpolator = rec); grid = [0.0])
        @test all(t -> length(t.z) == 2 && first(t.z) == 0, rec.tables)

        # A type stored in the solver keeps `interpolant` dispatch static.
        @test BackgroundSolver(
            BackgroundCosmology._GRID_ALG,
            BackgroundCosmology._AGE_ALG,
            Float64,
        ).interpolator ===
            Float64
        @test typeof(BackgroundSolver(; interpolator = Float64)).parameters[3] ==
            Core.Typeof(Float64)

        zq = [0.05, 0.35, 1.234, 2.9]
        for (method, rtol) in ((PlainLinear(), 2.0e-4), (PlainHermite(), 1.0e-8))
            alg = BackgroundSolver(; interpolator = method)
            sol = @inferred solve(c, alg; grid)
            for f in INTEGRAL_OBSERVABLES
                @test all(isapprox.(f(sol, zq), f.(c, zq); rtol))
            end
            @test_throws DomainError luminosity_distance(sol, 3.1)
            @test_throws DomainError luminosity_distance(sol, [0.5, 3.1])
            θ = [67.0, 0.315, -0.9, 0.2]
            cached(p) = luminosity_distance(solve(FlatW0WaCDM(p...), alg; grid), 1.234)
            direct(p) = luminosity_distance(FlatW0WaCDM(p...), 1.234)
            @test ForwardDiff.gradient(cached, θ) ≈
                ForwardDiff.gradient(direct, θ) rtol = 10rtol
        end
        sol = solve(c, BackgroundSolver(; interpolator = PlainHermite()); grid)
        @test ForwardDiff.derivative(z -> comoving_volume(sol, z), 1.234) ≈
            ForwardDiff.derivative(z -> comoving_volume(c, z), 1.234) rtol = 1.0e-6
    end
end
