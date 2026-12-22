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

# Minimal 0-based AbstractVector to test 1-based indexing checks without extra dependencies.
struct ZeroBasedVector{T} <: AbstractVector{T}
    data::Vector{T}
end
Base.size(v::ZeroBasedVector) = size(v.data)
Base.axes(v::ZeroBasedVector) = (0:(length(v.data) - 1),)
Base.getindex(v::ZeroBasedVector, i::Int) = v.data[i + 1]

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
        asym = Hubble.FixedRule([-0.5, 0.75], [0.6, 1.4])
        expected = cumsum([
            Hubble.integrate(_quad_expf, l, h, nothing, asym)
            for (l, h) in zip(lo, hi)
        ])
        @test Hubble.integrate_cumulative(_quad_expf, lo, hi, nothing, asym) ≈ expected

        # Finite bounds are enforced on the public integrate API.
        @test_throws DomainError Hubble.integrate(_quad_expf, -Inf, 1.0, nothing, rule)
        @test_throws DomainError Hubble.integrate(_quad_expf, 0.0, Inf, nothing, rule)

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

    @testset "FixedRule and GaussLegendreRule" begin
        # One node at the left end: asymmetric, so sign and midpoint mistakes show.
        left = Hubble.FixedRule([-1.0], [2.0])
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

        # Value equality and hash.
        rule2 = Hubble.GaussLegendreRule(4)
        @test rule == rule2
        @test hash(rule) == hash(rule2)
        @test rule != Hubble.GaussLegendreRule(5)

        # Host input vectors are copied on construction.
        nodes = [-0.5, 0.5]
        weights = [1.0, 1.0]
        copied = Hubble.FixedRule(nodes, weights)
        nodes[1] = 10.0
        weights[1] = 10.0
        @test copied.nodes == [-0.5, 0.5]
        @test copied.weights == [1.0, 1.0]

        # Validation of GaussLegendreRule and FixedRule.
        @test_throws ArgumentError Hubble.GaussLegendreRule(0)
        @test_throws ArgumentError Hubble.GaussLegendreRule(-1)
        @test_throws ArgumentError Hubble.GaussLegendreRule(true)
        @test_throws ArgumentError Hubble.FixedRule(Float64[], Float64[])
        @test_throws ArgumentError Hubble.FixedRule([0.0], [1.0, 1.0])
        @test_throws ArgumentError Hubble.FixedRule(
            ZeroBasedVector([0.0]),
            ZeroBasedVector([2.0]),
        )
        @test_throws ArgumentError Hubble.FixedRule([-2.0], [2.0])
        @test_throws ArgumentError Hubble.FixedRule([2.0], [2.0])
        @test_throws ArgumentError Hubble.FixedRule([NaN], [2.0])
        @test_throws ArgumentError Hubble.FixedRule([0.0 + 1.0im], [2.0])
        node_err = try
            Hubble.FixedRule([0.0, 2.0], [1.0, 1.0])
        catch e
            e
        end
        @test node_err isa ArgumentError
        @test occursin("nodes[2]", node_err.msg)
        @test occursin("2.0", node_err.msg)
        @test_throws ArgumentError Hubble.FixedRule([0.25, 0.75], [0.5, 0.5])
        @test_throws ArgumentError Hubble.FixedRule([0.0], [2.0 + 1.0im])
        @test_throws ArgumentError Hubble.FixedRule([0.0], [NaN])

        # BigFloat rules propagate through integration.
        x, w = gausslegendre(4)
        big_rule = Hubble.FixedRule(big.(x), big.(w))
        @test big_rule isa Hubble.FixedRule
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

        # Closed FixedRule rejected immediately at BackgroundSolver construction.
        simpson = Hubble.FixedRule([-1.0, 0.0, 1.0], [1, 4, 1] ./ 3)
        @test_throws ArgumentError BackgroundSolver(; age_integrator = simpson)
        @test_throws ArgumentError solve(
            c,
            BackgroundSolver(; age_integrator = simpson);
            grid = [1.0],
        )

        # Right-closed, left-open rule is accepted as age_integrator.
        right = Hubble.FixedRule([1.0], [2.0])
        right_solver = BackgroundSolver(; age_integrator = right)
        @test isfinite(solve(c, right_solver; grid = [1.0]).age_today)

        # Positional BackgroundSolver rejects non-Bool Val flags.
        @test_throws ArgumentError BackgroundSolver(
            rule,
            rule,
            nothing,
            Val(:bad),
            Val(true),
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
