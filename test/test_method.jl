using Hubble
using FastGaussQuadrature: gausslegendre
using ForwardDiff
using Integrals
using Test

const COSMOLOGIES = (
    FlatLCDM(67.0, 0.315),
    FlatWCDM(67.0, 0.315, -0.9),
    FlatW0WaCDM(67.0, 0.315, -0.9, 0.2),
)
const TIGHT = (; reltol = 1.0e-13, abstol = 0.0)

import Hubble: integrate

# Integrands take `(x, p)`, as in an `IntegralProblem`.
expf(x, _) = exp(x)
idf(x, _) = x
inv_E(z, c) = inv(E(c, z))

# A user-defined rule built from `FixedRule`, as the tutorial describes.
struct TwoPanelRule end

function integrate(f, lo, hi, p, ::TwoPanelRule)
    mid = (lo + hi) / 2
    rule = Hubble.GaussLegendreRule(8)
    return integrate(f, lo, mid, p, rule) + integrate(f, mid, hi, p, rule)
end

@testset "integrate" begin
    rule = Hubble.GaussLegendreRule(4)
    @test integrate(expf, 0.0, 1.0, nothing, rule) ≈ expm1(1.0) rtol = 1.0e-9
    hi = [0.0, 0.1, 0.7, 1.0]
    lo = Hubble._interval_starts(hi)
    @test Hubble.integrate_cumulative(idf, lo, hi, nothing, rule) ≈ hi.^2 ./ 2

    gl(n) = Integrals.GaussLegendre(; n)
    @test integrate(expf, 0.0, 1.0, nothing, gl(10)) ≈ exp(1) - 1 rtol = 1.0e-14
    @test integrate(expf, 0.0, 1.0, nothing, (QuadGKJL(), TIGHT)) ≈
        exp(1) - 1 rtol = 1.0e-13
    # Composite rules and a precomputed-node constructor go through the same path.
    @test integrate(
        expf,
        0.0,
        1.0,
        nothing,
        Integrals.GaussLegendre(; n = 5, subintervals = 4),
    ) ≈
        exp(1) - 1 rtol = 1.0e-14
    @test integrate(
        expf,
        0.0,
        1.0,
        nothing,
        Integrals.GaussLegendre(gausslegendre(10)...),
    ) ==
        integrate(expf, 0.0, 1.0, nothing, gl(10))
    @test_throws ArgumentError integrate(idf, 0.0, 1.0, nothing, :foo)
    err = try
        solve(COSMOLOGIES[1], BackgroundSolver(; integrator = :foo); grid = [1.0])
    catch e
        e
    end
    @test err isa ArgumentError
    @test occursin(":foo", err.msg)
    @test occursin("GaussLegendreRule", err.msg)
    @test occursin("using Integrals", err.msg)
end

@testset "FixedRule" begin
    # One node at the left end: asymmetric, so sign and midpoint mistakes show.
    left = Hubble.FixedRule([-1.0], [2.0])
    @test integrate(idf, 1.0, 3.0, nothing, left) == 2.0
    @test Hubble.integrate_cumulative(idf, [1.0, 3.0], [3.0, 4.0], nothing, left) ==
        [2.0, 5.0]
    c = COSMOLOGIES[1]
    sol = solve(c, BackgroundSolver(; integrator = left); grid = [1.0, 2.0])
    @test sol.distance_integral ≈ cumsum([1.0, inv_E(1.0, c)])

    vecf(x, _) = [x, x^2]
    rule = Hubble.GaussLegendreRule(4)
    @test integrate(vecf, 0.0, 1.0, nothing, rule) ≈ [1 / 2, 1 / 3]

    @test_throws ArgumentError Hubble.GaussLegendreRule(0)
    @test_throws ArgumentError Hubble.FixedRule([0.0], [1.0, 1.0])
    @test_throws ArgumentError Hubble.FixedRule([2.0], [2.0])
    @test_throws ArgumentError Hubble.FixedRule([0.25, 0.75], [0.5, 0.5])
    @test_throws ArgumentError Hubble.FixedRule([0.0], [2.0 + 1.0im])
    x, w = gausslegendre(4)
    @test Hubble.FixedRule(big.(x), big.(w)) isa Hubble.FixedRule

    simpson = Hubble.FixedRule([-1.0, 0.0, 1.0], [1, 4, 1] ./ 3)
    @test_throws ArgumentError solve(
        c,
        BackgroundSolver(; age_integrator = simpson);
        grid = [1.0],
    )
end

@testset "custom rule type" begin
    c = COSMOLOGIES[1]
    grid = [0.5, 1.0, 2.0]
    solver = BackgroundSolver(;
        integrator = TwoPanelRule(),
        age_integrator = TwoPanelRule(),
    )
    sol = solve(c, solver; grid)
    @test comoving_radial_distance(sol) ≈ comoving_radial_distance.(c, grid) rtol = 1.0e-10
    @test sol.age_today ≈ age(c) rtol = 1.0e-8
end

@testset "host values are unchanged" begin
    # Bit-identical values from the pre-Integrals.jl implementation on the same rules.
    c = COSMOLOGIES[3]
    @test luminosity_distance(c, 1.0) ≈ 6659.693952729025 rtol = 1.0e-14
    @test age(c) ≈ 13.544787150101712 rtol = 1.0e-14
    sol = solve(c; grid = range(0, 10, 101))
    @test last(sol.distance_integral) ≈ 2.1170324150216415 rtol = 1.0e-14
    @test last(sol.lookback_integral) ≈ 0.8956082671818621 rtol = 1.0e-14
end

# Distance to `z` with a chosen algorithm: the solver integrates `1/E` in z′, independently
# of the change of variables the plain method uses.
function solved_distance(c, z, integrator)
    sol = solve(c, BackgroundSolver(; integrator, lookback = false); grid = [z])
    return only(comoving_radial_distance(sol))
end

@testset "algorithms agree with the default" begin
    zs = (0.1, 1.0, 5.0, 20.0)
    for c in COSMOLOGIES, z in zs
        d0 = comoving_radial_distance(c, z)
        @test solved_distance(c, z, Integrals.GaussLegendre(; n = 80)) ≈ d0 rtol = 1.0e-12
        @test solved_distance(c, z, (QuadGKJL(), TIGHT)) ≈ d0 rtol = 1.0e-11
        # A composite rule.
        @test solved_distance(c, z, Integrals.GaussLegendre(; n = 20, subintervals = 8)) ≈
            d0 rtol = 1.0e-12
    end
    for c in COSMOLOGIES, z in (0.5, 2.0, 1000.0)
        @test Hubble._age(c, z, Integrals.GaussLegendre(; n = 100)) ≈
            age(c, z) rtol = 1.0e-12
        @test Hubble._age(c, z, (QuadGKJL(), TIGHT)) ≈ age(c, z) rtol = 1.0e-11
    end
    c = COSMOLOGIES[3]
    z_grid = collect(LinRange(0.0, 20.0, 129))
    sol0 = solve(c; grid = z_grid)
    sol = solve(c, BackgroundSolver(; integrator = (QuadGKJL(), TIGHT)); grid = z_grid)
    @test comoving_radial_distance(sol) ≈ comoving_radial_distance(sol0) rtol = 1.0e-11
    @test lookback_time(sol) ≈ lookback_time(sol0) rtol = 1.0e-11
end

@testset "solver integrator is used on each interval" begin
    c = COSMOLOGIES[2]
    m = Integrals.GaussLegendre(;
        n = 2,
    ) # deliberately crude, so the default can't pass by accident
    z = [0.2, 1.0, 2.0]
    d_c = comoving_radial_distance(solve(c, BackgroundSolver(; integrator = m); grid = z))
    @test d_c[1] ≈ hubble_distance(c) * integrate(inv_E, 0.0, first(z), c, m) rtol = 1.0e-14
    @test d_c != comoving_radial_distance(solve(c; grid = z))
end

@testset "high redshift and the particle horizon" begin
    # Reference: the same distance on a heavily subdivided rule in z′, which needs no
    # change of variables.
    function reference(c, z)
        alg = Integrals.GaussLegendre(; n = 50, subintervals = 4000)
        return hubble_distance(c) * integrate(inv_E, 0.0, z, c, alg)
    end
    for c in COSMOLOGIES
        for z in (100.0, 1100.0, 1.0e4)
            @test comoving_radial_distance(c, z) ≈ reference(c, z) rtol = 1.0e-12
        end
        horizon = comoving_radial_distance(c, Inf)
        # The same integral in `u`, whose upper limit is 1 at z = Inf, on other algorithms.
        in_u(alg) = hubble_distance(c) *
            integrate(Hubble._radial_integrand, 0.0, 1.0, c, alg)
        @test in_u(Integrals.GaussLegendre(; n = 400)) ≈ horizon rtol = 1.0e-13
        @test in_u((HCubatureJL(), TIGHT)) ≈ horizon rtol = 1.0e-11
        @test horizon > comoving_radial_distance(c, 1.0e8)
    end
    # Small and negative redshifts keep full relative accuracy.
    c = COSMOLOGIES[1]
    @test comoving_radial_distance(c, 0.0) == 0
    @test comoving_radial_distance(c, 1.0e-10) ≈ hubble_distance(c) * 1.0e-10 rtol = 1.0e-9
    @test comoving_radial_distance(c, -0.5) ≈ reference(c, -0.5) rtol = 1.0e-12
    # dd_c/dz = d_H / E(z), including at z = 0.
    for z in (0.0, 1.0, 1100.0)
        @test ForwardDiff.derivative(x -> comoving_radial_distance(c, x), z) ≈
            hubble_distance(c) / E(c, z) rtol = 1.0e-10
    end
end

# The native scalar kernels should avoid intermediate arrays.
@testset "default path allocates a small constant" begin
    c = COSMOLOGIES[3]
    comoving_radial_distance(c, 1.3)
    age(c, 0.5)
    @test (@allocated comoving_radial_distance(c, 1.3)) < 512
    @test (@allocated age(c, 0.5)) < 512
end
