using BackgroundCosmology
using ForwardDiff
using Integrals
using Test

import DataInterpolations as DI
using BackgroundCosmology: hermite_interpolator, pchip_interpolator

linear_interpolator(z, y, _) = DI.LinearInterpolation(y, z)
left_endpoint(z, y, _) = DI.ConstantInterpolation(y, z; dir = :left)

@testset "Background solution" begin
    grid = range(0.0, 4.0; length = 401)
    queries = [3.137, 0.234, 1.75, 0.234]
    observables = (
        E, hubble_parameter, w, comoving_radial_distance, comoving_transverse_distance,
        angular_diameter_distance, luminosity_distance, distmod, comoving_volume,
        comoving_volume_element, age, lookback_time,
    )
    for c in COSMOLOGIES
        sol = @inferred solve(c; grid)
        @test sol isa CosmologySolution
        @test hubble_distance(sol) == hubble_distance(c)
        @test age(sol, 0.0) ≈ age(c) rtol = 1.0e-12
        @test lookback_time(sol, 0.0) == 0
        for f in observables
            native = f(sol)
            @test native == f(sol, grid)
            @test all(isapprox.(native, f(sol, collect(grid)); rtol = 1.0e-14))
            @test all(isapprox.(native, f.(c, grid); rtol = 1.0e-10, atol = 1.0e-13))
            @test f(sol, queries) ≈ f.(sol, queries) rtol = 1.0e-14
            @test all(isapprox.(f(sol, queries), f.(c, queries); rtol = 2.0e-9))
        end
        tab = distance_and_volume_grid(c, grid)
        @test distance_and_volume_grid(sol) == tab
        @test distance_and_volume_grid(sol, queries).luminosity_distance ≈
            luminosity_distance(sol, queries)
        @test luminosity_distance(sol) ≈ tab.luminosity_distance
        @test 4π .* comoving_volume_element(sol) ≈ tab.differential_comoving_volume
    end

    @testset "algorithm and domain" begin
        c = last(COSMOLOGIES)
        nodes = [0.1, 0.3, 1.0, 2.5]
        alg = BackgroundSolver(; integrator = (QuadGKJL(), TIGHT), interpolator = linear_interpolator)
        sol = solve(c, alg; grid = nodes)
        @test comoving_radial_distance(sol) ≈ comoving_radial_distance.(c, nodes) rtol = 1.0e-12
        @test age(sol) ≈ age.(c, nodes) rtol = 1.0e-12
        for f in (comoving_radial_distance, lookback_time)
            @test f(sol, 0.05) ≈ f(sol, 0.1) / 2
            @test f(sol, 0.2) ≈ (f(sol, 0.1) + f(sol, 0.3)) / 2
            @test_throws DomainError f(sol, -0.01)
            @test_throws DomainError f(sol, 2.6)
        end
        @test luminosity_distance(sol, 0.2) ≈ 1.2 * comoving_radial_distance(sol, 0.2)
        coarse = BackgroundSolver(; integrator = GaussLegendreRule(1))
        @test comoving_radial_distance(solve(c, coarse; grid = nodes)) ≈
            distance_and_volume_grid(c, nodes; method = coarse.integrator).comoving_distance
        step = solve(c, BackgroundSolver(; interpolator = left_endpoint); grid = nodes)
        @test lookback_time(step, 0.2) == first(lookback_time(step))
        @test comoving_radial_distance(step, nodes) == comoving_radial_distance(step)
    end

    @testset "grid validation" begin
        c = first(COSMOLOGIES)
        @test_throws ArgumentError solve(c; grid = Float64[])
        @test_throws ArgumentError solve(c; grid = [0.0, 0.5, 0.5])
        @test_throws ArgumentError solve(c; grid = [0.0, 1.0, 0.5])
        @test_throws ArgumentError solve(c; grid = [-0.1, 0.5])
        @test_throws ArgumentError solve(c; grid = [0.0, NaN])
        @test_throws ArgumentError solve(c; grid = [0.0, Inf])
        err = try
            solve(c; grid = [0.0, 1.0, 0.5])
        catch e
            e
        end
        @test occursin("grid[3]", err.msg)
        g = [0.0, 0.5, 1.0]
        sol = solve(c; grid = g)
        g[2] = 0.7
        @test sol.grid == [0.0, 0.5, 1.0]
    end

    @testset "queries and edge cases" begin
        c = last(COSMOLOGIES)
        nodes = [0.2, 0.5, 1.0, 2.0]
        sol = solve(c; grid = nodes)
        direct(z) = comoving_radial_distance(c, z)
        # Interior node, last node and implicit origin.
        @test comoving_radial_distance(sol, 0.5) ≈ direct(0.5) rtol = 1.0e-9
        @test comoving_radial_distance(sol, 2.0) ≈ direct(2.0) rtol = 1.0e-7
        @test comoving_radial_distance(sol, 0.0) == 0
        @test lookback_time(sol, 0.0) == 0
        for z in (0.05, 0.1, 0.35, 1.5)
            @test comoving_radial_distance(sol, z) ≈ direct(z) rtol = 1.0e-3
            @test lookback_time(sol, z) ≈ lookback_time(c, z) rtol = 2.0e-2
        end
        @test_throws DomainError comoving_radial_distance(sol, [0.5, 2.1])
        @test_throws DomainError comoving_radial_distance(sol, [-1.0e-3, 0.5])
        @test_throws DomainError comoving_radial_distance(sol, NaN)
        @test_throws DomainError comoving_radial_distance(sol, [0.5, NaN])
        @test_throws DomainError lookback_time(sol, nextfloat(2.0))
        # Single-node grids.
        one_node = solve(c; grid = [0.0])
        @test comoving_radial_distance(one_node) == [0.0]
        @test comoving_radial_distance(one_node, 0.0) == 0
        @test_throws DomainError comoving_radial_distance(one_node, 0.1)
        far = solve(c; grid = [1.5])
        @test comoving_radial_distance(far, 1.5) ≈ direct(1.5) rtol = 1.0e-5
        @test comoving_radial_distance(far, 0.0) == 0
        @test comoving_radial_distance(far, 0.75) ≈ direct(0.75) rtol = 1.0e-2
        # Stored grid is a copy; the values at `sol.grid` do not alias the solution.
        d = comoving_radial_distance(sol)
        d .= 0
        @test comoving_radial_distance(sol) == hubble_distance(sol) .* sol.distance_integral
    end

    @testset "interpolators" begin
        c = last(COSMOLOGIES)
        fine = range(0.3, 3.0; length = 28)
        zq = [0.35, 0.77, 1.9]
        exact = comoving_radial_distance.(c, zq)
        for itp in (hermite_interpolator, pchip_interpolator, (z, y, _) -> DI.CubicSpline(y, z))
            sol = solve(c, BackgroundSolver(; interpolator = itp); grid = fine)
            @test comoving_radial_distance(sol, zq) ≈ exact rtol = 1.0e-3
            @test comoving_radial_distance(sol, 0.0) == 0
        end
        # The gap [0, 0.3] is bridged with the exact slope only by the Hermite default.
        sol = solve(c; grid = fine)
        @test comoving_radial_distance(sol, 0.1) ≈ comoving_radial_distance(c, 0.1) rtol = 1.0e-3
    end

    @testset "ForwardDiff" begin
        θ = [67.0, 0.315, -0.9, 0.2]
        c = FlatW0WaCDM(θ...)
        sol = solve(c; grid)
        for f in (luminosity_distance, age, lookback_time)
            direct(p) = f(FlatW0WaCDM(p...), 1.234)
            cached(p) = f(solve(FlatW0WaCDM(p...); grid), 1.234)
            @test ForwardDiff.gradient(cached, θ) ≈ ForwardDiff.gradient(direct, θ) rtol = 1.0e-8
            @test ForwardDiff.derivative(z -> f(sol, z), 1.234) ≈
                ForwardDiff.derivative(z -> f(c, z), 1.234) rtol = 1.0e-6
        end
    end
end

# Only the five background primitives are needed by the generic observables.
struct ExampleBackground end
BackgroundCosmology.H₀(::ExampleBackground) = 70.0
BackgroundCosmology.E(::ExampleBackground, z) = 1 .+ z
BackgroundCosmology.comoving_radial_distance(::ExampleBackground, z) = 10 .* z
BackgroundCosmology.comoving_transverse_distance(::ExampleBackground, z) = 12 .* z
BackgroundCosmology.age(::ExampleBackground, z) = 14 ./ (1 .+ z)

@testset "Background interface" begin
    sol = ExampleBackground()
    for z in (1.0, [0.5, 1.0])
        @test hubble_parameter(sol, z) == 70 .* (1 .+ z)
        @test hubble_distance(sol, z) == (299792.458 / 70) ./ (1 .+ z)
        @test angular_diameter_distance(sol, z) == 12 .* z ./ (1 .+ z)
        @test luminosity_distance(sol, z) == 12 .* z .* (1 .+ z)
        @test lookback_time(sol, z) == 14 .- age(sol, z)
    end
    z = [0.5, 1.0]
    table = distance_and_volume_grid(sol, z)
    @test table.comoving_distance == 10 .* z
    @test table.luminosity_distance == luminosity_distance(sol, z)
    @test table.differential_comoving_volume ≈ 4π .* comoving_volume_element(sol, z)
end
