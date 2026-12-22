using Hubble
using DataInterpolations:
    CubicHermiteSpline,
    CubicSpline,
    LinearInterpolation,
    PCHIPInterpolation,
    QuadraticSpline
using FastGaussQuadrature: gausslegendre
using ForwardDiff
using Integrals
using Test

const HERMITE = BackgroundSolver(; interpolator = CubicHermiteSpline)

@testset "Background solution" begin
    grid = range(0.0, 4.0; length = 401)
    queries = [3.137, 0.234, 1.75, 0.234]
    observables = (
        E,
        hubble_parameter,
        w,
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
    for c in COSMOLOGIES
        sol = @inferred solve(c, HERMITE; grid)
        @test sol isa CosmologySolution
        @test hubble_distance(sol) == hubble_distance(c)
        @test age(sol, 0.0) ≈ age(c) rtol = 1.0e-12
        @test lookback_time(sol, 0.0) == 0
        for f in observables
            native = f(sol)
            @test native == f(sol, grid)
            @test native == f(solve(c; grid))
            @test all(isapprox.(native, f(sol, collect(grid)); rtol = 1.0e-14))
            @test all(isapprox.(native, f.(c, grid); rtol = 1.0e-10, atol = 1.0e-13))
            @test f(sol, queries) ≈ f.(sol, queries) rtol = 1.0e-14
            @test all(isapprox.(f(sol, queries), f.(c, queries); rtol = 2.0e-9))
        end
    end

    @testset "interpolated curved models" begin
        queries = [3.137, 0.234, 1.75]
        volumes = (comoving_volume, comoving_volume_element)
        distances = (
            comoving_transverse_distance,
            angular_diameter_distance,
            luminosity_distance,
        )
        for c in CURVED_MODELS
            sol = @inferred solve(c, HERMITE; grid)
            @test Ωₖ(sol) == Ωₖ(c)
            for f in (distances..., distmod, volumes...)
                @test f(sol, queries) ≈ f.(c, queries) rtol = 1.0e-8
                @test f(sol, 1.75) ≈ f(c, 1.75) rtol = 1.0e-8
            end
            @test ForwardDiff.derivative(z -> comoving_volume(sol, z), 1.234) ≈
                ForwardDiff.derivative(z -> comoving_volume(c, z), 1.234) rtol = 1.0e-6
        end
    end

    @testset "algorithm and domain" begin
        c = last(COSMOLOGIES)
        nodes = [0.1, 0.3, 1.0, 2.5]
        alg = BackgroundSolver(;
            integrator = (QuadGKJL(), TIGHT),
            interpolator = LinearInterpolation,
        )
        sol = solve(c, alg; grid = nodes)
        @test comoving_radial_distance(sol) ≈
            comoving_radial_distance.(c, nodes) rtol = 1.0e-12
        @test age(sol) ≈ age.(c, nodes) rtol = 1.0e-12
        for f in (comoving_radial_distance, lookback_time)
            @test f(sol, 0.05) ≈ f(sol, 0.1) / 2
            @test f(sol, 0.2) ≈ (f(sol, 0.1) + f(sol, 0.3)) / 2
            @test_throws DomainError f(sol, -0.01)
            @test_throws DomainError f(sol, 2.6)
        end
        @test luminosity_distance(sol, 0.2) ≈ 1.2 * comoving_radial_distance(sol, 0.2)
        coarse = BackgroundSolver(; integrator = Integrals.GaussLegendre(gausslegendre(
            1,
        )...))
        @test comoving_radial_distance(solve(c, coarse; grid = nodes)) ≈
            hubble_distance(c) .*
                cumsum(
                    _integrate.(
                        inv_E,
                        [0.0; nodes[1:(end - 1)]],
                        nodes,
                        Ref(c),
                        Ref(coarse.integrator),
                    ),
                )
        # The age today uses `alg.age_integrator`, not `alg.integrator`, so even a one-node
        # integrator leaves it exact; only the lookback integral changes.
        coarse_sol = solve(
            c,
            BackgroundSolver(;
                integrator = coarse.integrator,
                interpolator = CubicHermiteSpline,
            );
            grid = nodes,
        )
        @test coarse_sol.age_today == age(c)
        @test age(coarse_sol, 0.0) == age(c)
        @test age(coarse_sol) == age(c) .- lookback_time(coarse_sol)
    end

    @testset "age integrator" begin
        c = first(COSMOLOGIES)
        @test solve(c; grid = [0.0, 1.0]).age_today == age(c)
        crude = Integrals.GaussLegendre(; n = 3)
        sol = solve(c, BackgroundSolver(; age_integrator = crude); grid = [0.0, 1.0])
        @test sol.age_today == Hubble._age(c, 0, crude)
        @test sol.age_today != age(c)
    end

    @testset "skipped integrals" begin
        c = last(COSMOLOGIES)
        nodes = [0.0, 0.5, 1.0, 2.0]
        distances = (
            comoving_radial_distance,
            comoving_transverse_distance,
            angular_diameter_distance,
            luminosity_distance,
            distmod,
            comoving_volume,
            comoving_volume_element,
        )
        times = (lookback_time, age)
        for interpolator in (nothing, CubicHermiteSpline)
            full = solve(c, BackgroundSolver(; interpolator); grid = nodes)
            for (flag, kept, skipped) in (
                    (:lookback, distances, times),
                    (:distance, times, distances),
                )
                alg = BackgroundSolver(; interpolator, (flag => false,)...)
                sol = solve(c, alg; grid = nodes)
                for f in kept
                    @test f(sol) == f(full)
                    interpolator === nothing || @test f(sol, 0.7) == f(full, 0.7)
                end
                for f in skipped, args in ((), (0.5,), ([0.5],))
                    @test_throws "BackgroundSolver($flag = true)" f(sol, args...)
                end
                @test E(sol) == E(full)
                @test sol.age_today == full.age_today
            end
            neither = BackgroundSolver(; interpolator, distance = false, lookback = false)
            sol = solve(c, neither; grid = nodes)
            @test sol.distance_integral === sol.lookback_integral === nothing
            @test sol.distance_interpolant === sol.lookback_interpolant === nothing
        end
        solve_distances(c, z) = solve(c, BackgroundSolver(; lookback = false); grid = z)
        @test (@inferred solve_distances(c, nodes)).lookback_integral === nothing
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
        # The solution keeps a reference to the grid and does not copy it.
        g = [0.0, 0.5, 1.0]
        sol = solve(c, HERMITE; grid = g)
        @test sol.grid === g
        @test comoving_radial_distance(sol, 0.5) ≈
            comoving_radial_distance(c, 0.5) rtol = 1.0e-8
    end

    @testset "queries and edge cases" begin
        c = last(COSMOLOGIES)
        nodes = [0.2, 0.5, 1.0, 2.0]
        sol = solve(c, HERMITE; grid = nodes)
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
        # Scalars, vectors with a single out-of-range element, and NaN.
        @test_throws DomainError comoving_radial_distance(sol, [0.5, 2.1])
        @test_throws DomainError comoving_radial_distance(sol, [-1.0e-3, 0.5])
        @test_throws DomainError luminosity_distance(sol, [0.3, 0.5, 2.0 + 1.0e-9, 1.0])
        @test_throws DomainError comoving_radial_distance(sol, NaN)
        @test_throws DomainError comoving_radial_distance(sol, [0.5, NaN])
        @test_throws DomainError lookback_time(sol, nextfloat(2.0))
        # Single-node grids.
        one_node = solve(c, HERMITE; grid = [0.0])
        @test comoving_radial_distance(one_node) == [0.0]
        @test comoving_radial_distance(one_node, 0.0) == 0
        @test_throws DomainError comoving_radial_distance(one_node, 0.1)
        far = solve(c, HERMITE; grid = [1.5])
        @test comoving_radial_distance(far, 1.5) ≈ direct(1.5) rtol = 1.0e-5
        @test comoving_radial_distance(far, 0.0) == 0
        @test comoving_radial_distance(far, 0.75) ≈ direct(0.75) rtol = 1.0e-2
    end

    @testset "returned arrays never alias the solution" begin
        c = last(COSMOLOGIES)
        for sol in (
                solve(c; grid = [0.2, 0.5, 1.0]),
                solve(c, HERMITE; grid = [0.2, 0.5, 1.0]),
            )
            for f in observables
                expected = copy(f(sol))
                f(sol) .= -1
                f(sol, sol.grid) .= -1
                @test f(sol) == expected
            end
            @test sol.distance_integral ==
                solve(c; grid = [0.2, 0.5, 1.0]).distance_integral
        end
    end

    @testset "DataInterpolations types" begin
        c = last(COSMOLOGIES)
        fine = range(0.3, 3.0; length = 28)
        zq = [0.35, 0.77, 1.9]
        exact = comoving_radial_distance.(c, zq)
        θ = [67.0, 0.315, -0.9, 0.2]
        direct(p) = luminosity_distance(FlatW0WaCDM(p...), 1.234)
        for (T, rtol) in (
                (CubicHermiteSpline, 1.0e-7),
                (PCHIPInterpolation, 1.0e-3),
                (CubicSpline, 1.0e-3),
                (QuadraticSpline, 1.0e-3),
                (LinearInterpolation, 2.0e-3),
            )
            alg = BackgroundSolver(; interpolator = T)
            @test alg.interpolator === T
            # A positive first node: the origin is prepended for every type.
            sol = @inferred solve(c, alg; grid = fine)
            @test sol.distance_interpolant isa
                (T === PCHIPInterpolation ? CubicHermiteSpline : T)
            @test comoving_radial_distance(sol, zq) ≈ exact rtol = rtol
            @test comoving_radial_distance(sol, 0.0) == 0
            @test lookback_time(sol, 0.0) == 0
            @test_throws DomainError comoving_radial_distance(sol, 3.01)
            cached(p) = luminosity_distance(
                solve(FlatW0WaCDM(p...), alg; grid = fine),
                1.234,
            )
            @test ForwardDiff.gradient(cached, θ) ≈
                ForwardDiff.gradient(direct, θ) rtol = 10rtol
        end
        # The gap [0, 0.3] is bridged with the exact slope only by the Hermite spline.
        sol = solve(c, HERMITE; grid = fine)
        @test comoving_radial_distance(sol, 0.1) ≈
            comoving_radial_distance(c, 0.1) rtol = 1.0e-3
        # PCHIP and cubic splines need three nodes, counting the prepended origin.
        @test_throws ArgumentError solve(
            c,
            BackgroundSolver(; interpolator = CubicSpline);
            grid = [0.0, 1.0],
        )
        @test solve(
            c,
            BackgroundSolver(; interpolator = CubicSpline);
            grid = [0.5, 1.0],
        ) isa
            CosmologySolution
    end

    @testset "ForwardDiff" begin
        θ = [67.0, 0.315, -0.9, 0.2]
        c = FlatW0WaCDM(θ...)
        sol = solve(c, HERMITE; grid)
        for f in (luminosity_distance, comoving_volume, distmod, age, lookback_time)
            direct(p) = f(FlatW0WaCDM(p...), 1.234)
            cached(p) = f(solve(FlatW0WaCDM(p...), HERMITE; grid), 1.234)
            @test ForwardDiff.gradient(cached, θ) ≈
                ForwardDiff.gradient(direct, θ) rtol = 1.0e-8
            @test ForwardDiff.derivative(z -> f(sol, z), 1.234) ≈
                ForwardDiff.derivative(z -> f(c, z), 1.234) rtol = 1.0e-6
        end
        # The grid-only path differentiates through the parameters too.
        native(p) = sum(luminosity_distance(solve(FlatW0WaCDM(p...); grid)))
        direct_sum(p) = sum(luminosity_distance.(FlatW0WaCDM(p...), grid))
        @test ForwardDiff.gradient(native, θ) ≈
            ForwardDiff.gradient(direct_sum, θ) rtol = 1.0e-10
    end
end

@testset "Hubble time and inverse lookback time of a solution" begin
    c = FlatLCDM(70.0, 0.3)
    sol = solve(c; grid = [0.0, 1.0])
    @test hubble_time(sol) == hubble_time(c)
    @test redshift_at_lookback_time(sol, 5.0) == redshift_at_lookback_time(c, 5.0)
end

@testset "inverse lookback time reuses the age of a solution" begin
    for c in (FlatLCDM(70.0, 0.3), FlatW0WaCDM(70.0, 0.3, -0.9, 0.2))
        sol = solve(c; grid = [0.0])
        for t in (0.0, 1.0, 10.0, Inf)
            @test redshift_at_lookback_time(sol, t) === redshift_at_lookback_time(c, t)
        end
        @test redshift_at_lookback_time(sol, sol.age_today) == Inf
        @test_throws DomainError redshift_at_lookback_time(sol, -0.1)
        @test_throws DomainError redshift_at_lookback_time(sol, NaN)

        # A deliberately coarse rule, so that its age differs from `age(c)`.
        coarse = BackgroundSolver(; age_integrator = Integrals.GaussLegendre(; n = 4))
        rough = solve(c, coarse; grid = [0.0])
        @test rough.age_today != age(c)
        @test redshift_at_lookback_time(rough, rough.age_today) == Inf
        @test isfinite(redshift_at_lookback_time(rough, prevfloat(rough.age_today)))
    end

    # The root solve uses the same coarse rule as `age_today`, so it starts at zero.
    c = FlatW0WaCDM(70.0, 0.3, -0.9, 0.2)
    coarse = BackgroundSolver(; age_integrator = Integrals.GaussLegendre(; n = 4))
    rough = solve(c, coarse; grid = [0.0])
    @test redshift_at_lookback_time(rough, 1.0e-12) ≈ 0 atol = 1.0e-10

    for build in (h -> FlatLCDM(h, 0.3), h -> FlatW0WaCDM(h, 0.3, -0.9, 0.2))
        cached(h) = redshift_at_lookback_time(solve(build(h); grid = [0.0]), 5.0)
        direct(h) = redshift_at_lookback_time(build(h), 5.0)
        @test ForwardDiff.derivative(cached, 70.0) ≈
            ForwardDiff.derivative(direct, 70.0) rtol = 1.0e-10
    end
end
