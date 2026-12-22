using BackgroundCosmology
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

const _integrate = BackgroundCosmology._integrate

# Integrands take `(x, p)`, as in an `IntegralProblem`.
expf(x, _) = exp(x)
idf(x, _) = x
dualf(x, _) = ForwardDiff.Dual(x, 1.0)
inv_E(z, c) = inv(E(c, z))

@testset "_integrate" begin
    gl(n) = Integrals.GaussLegendre(; n)
    @test _integrate(expf, 0.0, 1.0, nothing, gl(10)) ≈ exp(1) - 1 rtol = 1.0e-14
    @test _integrate(expf, 0.0, 1.0, nothing, (QuadGKJL(), TIGHT)) ≈
        exp(1) - 1 rtol = 1.0e-13
    # f's output type is kept, so dual-valued integrands work.
    @test _integrate(dualf, 0.0, 1.0, nothing, gl(3)) isa ForwardDiff.Dual
    # Composite rules and a precomputed-node constructor go through the same path.
    @test _integrate(
        expf,
        0.0,
        1.0,
        nothing,
        Integrals.GaussLegendre(; n = 5, subintervals = 4),
    ) ≈
        exp(1) - 1 rtol = 1.0e-14
    @test _integrate(
        expf,
        0.0,
        1.0,
        nothing,
        Integrals.GaussLegendre(gausslegendre(10)...),
    ) ==
        _integrate(expf, 0.0, 1.0, nothing, gl(10))
    @test_throws ArgumentError _integrate(idf, 0.0, 1.0, nothing, :foo)
    err = try
        solve(COSMOLOGIES[1], BackgroundSolver(; integrator = :foo); grid = [1.0])
    catch e
        e
    end
    @test err isa ArgumentError
    @test occursin("Symbol", err.msg)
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
        @test BackgroundCosmology._age(c, z, Integrals.GaussLegendre(; n = 100)) ≈
            age(c, z) rtol = 1.0e-12
        @test BackgroundCosmology._age(c, z, (QuadGKJL(), TIGHT)) ≈ age(c, z) rtol = 1.0e-11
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
    @test d_c[1] ≈
        hubble_distance(c) * _integrate(inv_E, 0.0, first(z), c, m) rtol = 1.0e-14
    @test d_c != comoving_radial_distance(solve(c; grid = z))
end

@testset "ForwardDiff through other algorithms" begin
    build(θ) = FlatW0WaCDM(θ[1], θ[2], θ[3], θ[4])
    θ0 = [67.0, 0.315, -0.9, 0.2]
    function solved(θ, alg)
        solver = BackgroundSolver(; integrator = alg, age_integrator = alg)
        return solve(build(θ), solver; grid = [0.5, 1.3])
    end
    quantities = (
        (
            sol -> last(comoving_radial_distance(sol)),
            θ -> comoving_radial_distance(build(θ), 1.3),
        ),
        (sol -> first(age(sol)), θ -> age(build(θ), 0.5)),
    )
    algs = (
        Integrals.GaussLegendre(; n = 80),
        (QuadGKJL(), TIGHT),
        Integrals.GaussLegendre(; n = 60),
    )
    for (q, plain) in quantities
        g0 = ForwardDiff.gradient(plain, θ0)
        for alg in algs
            @test ForwardDiff.gradient(θ -> q(solved(θ, alg)), θ0) ≈ g0 rtol = 1.0e-8
        end
    end
end

@testset "high redshift and the particle horizon" begin
    # Reference: the same distance on a heavily subdivided rule in z′, which needs no
    # change of variables.
    function reference(c, z)
        alg = Integrals.GaussLegendre(; n = 50, subintervals = 4000)
        return hubble_distance(c) * _integrate(inv_E, 0.0, z, c, alg)
    end
    for c in COSMOLOGIES
        for z in (100.0, 1100.0, 1.0e4)
            @test comoving_radial_distance(c, z) ≈ reference(c, z) rtol = 1.0e-12
        end
        horizon = comoving_radial_distance(c, Inf)
        # The same integral in `u`, whose upper limit is 1 at z = Inf, on other algorithms.
        in_u(alg) = hubble_distance(c) *
            _integrate(BackgroundCosmology._radial_integrand, 0.0, 1.0, c, alg)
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

# Only the SciML problem/solution wrappers allocate (160 bytes per call), not the quadrature.
@testset "default path allocates a small constant" begin
    c = COSMOLOGIES[3]
    comoving_radial_distance(c, 1.3)
    age(c, 0.5)
    @test (@allocated comoving_radial_distance(c, 1.3)) < 512
    @test (@allocated age(c, 0.5)) < 512
end
