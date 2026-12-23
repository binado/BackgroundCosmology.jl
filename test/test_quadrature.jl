using AbstractQuadratureRules: GaussChebyshevTRule
using FastGaussQuadrature: gausslegendre
using Hubble
using Test

# Runs before any test file loads Integrals, so only the native quadrature interface and
# user-defined rules are exercised here.

# A user-defined rule extending `Hubble.integrate`, as the tutorial describes.
struct TwoPanelRule end

function Hubble.integrate(f, lo, hi, p, ::TwoPanelRule)
    mid = (lo + hi) / 2
    rule = Hubble.GaussLegendreRule(8)
    return Hubble.integrate(f, lo, mid, p, rule) + Hubble.integrate(f, mid, hi, p, rule)
end

# A scalar-only rule that also specializes `Hubble.integrate_cumulative`.
struct ScalarMidpointRule end

function Hubble.integrate(f, lo, hi, p, ::ScalarMidpointRule)
    return (hi - lo) * f((lo + hi) / 2, p)
end

function Hubble.integrate_cumulative(f, lo, hi, p, rule::ScalarMidpointRule)
    return cumsum([Hubble.integrate(f, l, h, p, rule) for (l, h) in zip(lo, hi)])
end

_quad_expf(x, _) = exp(x)
_quad_idf(x, _) = x
_quad_inv_E(z, c) = inv(E(c, z))

_alloc_distance(c, z) = @allocated comoving_radial_distance(c, z)
_alloc_age(c, z) = @allocated age(c, z)

@testset "native quadrature (without Integrals.jl)" begin
    @test Base.get_extension(Hubble, :HubbleIntegralsExt) === nothing
    c = FlatLCDM(67.0, 0.315)

    @testset "integrate and integrate_cumulative" begin
        rule = Hubble.GaussLegendreRule(4)
        @test Hubble.integrate(_quad_expf, 0.0, 1.0, nothing, rule) ≈
            expm1(1.0) rtol = 1.0e-9
        hi = [0.0, 0.1, 0.7, 1.0]
        lo = Hubble._interval_starts(hi)
        @test Hubble.integrate_cumulative(_quad_idf, lo, hi, nothing, rule) ≈ hi.^2 ./ 2

        # Multi-node asymmetric rule on a nonlinear integrand checks node/weight alignment.
        asym = Hubble.GaussLegendreRule([-0.5, 0.75], [0.6, 1.4])
        expected = cumsum([
            Hubble.integrate(_quad_expf, l, h, nothing, asym)
            for (l, h) in zip(lo, hi)
        ])
        @test Hubble.integrate_cumulative(_quad_expf, lo, hi, nothing, asym) ≈ expected

        # Unsupported rules throw an actionable ArgumentError.
        @test_throws ArgumentError Hubble.integrate(_quad_idf, 0.0, 1.0, nothing, :foo)
        err = try
            solve(c, BackgroundSolver(; integrator = :foo); grid = [1.0])
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin(":foo", err.msg)
        @test occursin("GaussLegendreRule", err.msg)
        @test occursin("using Integrals", err.msg)
        @test_throws ArgumentError solve(
            c,
            BackgroundSolver(; age_integrator = :foo);
            grid = [1.0],
        )
    end

    @testset "fixed rules" begin
        # One node at the left end: asymmetric, so sign and midpoint mistakes show.
        left = Hubble.GaussLegendreRule([-1.0], [2.0])
        @test Hubble.integrate(_quad_idf, 1.0, 3.0, nothing, left) == 2.0
        @test Hubble.integrate_cumulative(
            _quad_idf,
            [1.0, 3.0],
            [3.0, 4.0],
            nothing,
            left,
        ) ==
            [2.0, 5.0]
        sol = solve(c, BackgroundSolver(; integrator = left); grid = [1.0, 2.0])
        @test sol.distance_integral ≈ cumsum([1.0, _quad_inv_E(1.0, c)])

        vecf(x, _) = [x, x^2]
        rule = Hubble.GaussLegendreRule(4)
        @test Hubble.integrate(vecf, 0.0, 1.0, nothing, rule) ≈ [1 / 2, 1 / 3]

        # BigFloat rules propagate through integration.
        x, w = gausslegendre(4)
        big_rule = Hubble.GaussLegendreRule(big.(x), big.(w))
        @test big_rule isa Hubble.GaussLegendreRule
        @test Hubble.integrate(_quad_expf, big(0.0), big(1.0), nothing, big_rule) isa
            BigFloat
        @test eltype(Hubble.integrate_cumulative(
            _quad_idf,
            [big(0.0), big(0.5)],
            [big(0.5), big(1.0)],
            nothing,
            big_rule,
        )) ==
            BigFloat

        # Positional BackgroundSolver rejects non-Bool Val flags.
        @test_throws ArgumentError BackgroundSolver(
            rule,
            rule,
            nothing,
            Val(:bad),
            Val(true),
        )
    end

    @testset "weighted rules are rejected" begin
        weighted = GaussChebyshevTRule(4)
        @test_throws MethodError Hubble.integrate(_quad_idf, 0.0, 1.0, nothing, weighted)
        @test_throws MethodError Hubble.integrate_cumulative(
            _quad_idf,
            [0.0],
            [1.0],
            nothing,
            weighted,
        )
        @test_throws MethodError solve(
            c,
            BackgroundSolver(; integrator = weighted);
            grid = [1.0],
        )
    end

    @testset "custom rule types" begin
        grid = [0.5, 1.0, 2.0]
        solver = BackgroundSolver(;
            integrator = TwoPanelRule(),
            age_integrator = TwoPanelRule(),
        )
        sol = solve(c, solver; grid)
        @test comoving_radial_distance(sol) ≈
            comoving_radial_distance.(c, grid) rtol = 1.0e-10
        @test sol.age_today ≈ age(c) rtol = 1.0e-8

        mp_solver = BackgroundSolver(;
            integrator = ScalarMidpointRule(),
            age_integrator = ScalarMidpointRule(),
        )
        mp_sol = solve(c, mp_solver; grid)
        @test mp_sol.distance_integral ≈
            cumsum([
                0.5 * _quad_inv_E(0.25, c),
                0.5 * _quad_inv_E(0.75, c),
                1.0 * _quad_inv_E(1.5, c),
            ])
        @test isfinite(mp_sol.age_today)
    end

    @testset "native scalar kernels do not allocate" begin
        c3 = FlatW0WaCDM(67.0, 0.315, -0.9, 0.2)
        _alloc_distance(c3, 1.3)
        _alloc_age(c3, 0.5)
        @test _alloc_distance(c3, 1.3) == 0
        @test _alloc_age(c3, 0.5) == 0
    end
end
