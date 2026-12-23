# Opt-in Mooncake and Enzyme tests in their own
# environment (like `test/reactant`) so the main suite stays light.
# Each backend is checked against ForwardDiff.
#
# Covered: both Mooncake and Enzyme cover the default fixed Gauss-Legendre path.
# Adaptive integrators such as `QuadGKJL()` are omitted because Mooncake cannot
# differentiate `QuadGK.cachedrule` (try/catch is unsupported); they are
# exercised under ForwardDiff only, in the `ForwardDiff-only propagation` testset below.
# Derivative-oracle consistency tests (interpolated vs direct, analytic
# derivative identities) remain in the main suite.

import DifferentiationInterface as DI
using Mooncake # activates the DifferentiationInterface extension
using DataInterpolations: CubicHermiteSpline
using DynamicQuantities: ustrip
import Enzyme
using ForwardDiff
using Hubble
using Integrals
using Test

const MOON = DI.AutoMooncake()
const MOON_FWD = DI.AutoMooncakeForward()
const FD = DI.AutoForwardDiff()

const GRID = collect(LinRange(0.0, 2.0, 65))
const SOLVER_ITP = BackgroundSolver(; interpolator = CubicHermiteSpline)
const H0Q = 67.0 * us"km/s/Constants.Mpc"

deriv_agree(f, x) = isapprox(
    DI.derivative(f, MOON, x),
    DI.derivative(f, FD, x);
    rtol = 1.0e-8,
    atol = 1.0e-10,
)
grad_agree(f, x) = all(
    isapprox.(DI.gradient(f, MOON, x), DI.gradient(f, FD, x); rtol = 1.0e-8, atol = 1.0e-8),
)

@testset "Mooncake via DifferentiationInterface" begin
    @test DI.check_available(MOON)
    @test DI.check_available(MOON_FWD)
    @test DI.check_available(FD)

    @testset "scalar derivatives" begin
        cases = (
            ("E wrt Ωₘ", om -> E(FlatLCDM(67.0, om), 1.0), 0.315),
            ("d_c wrt Ωₘ", om -> comoving_radial_distance(FlatLCDM(67.0, om), 1.5), 0.315),
            ("d_L wrt H₀", h -> luminosity_distance(FlatLCDM(h, 0.315), 1.5), 67.0),
            ("d_L wrt w0", w0 -> luminosity_distance(FlatWCDM(67.0, 0.315, w0), 1.5), -0.9),
            (
                "d_L wrt wa",
                wa -> luminosity_distance(FlatW0WaCDM(67.0, 0.315, -0.9, wa), 1.5),
                0.2,
            ),
            (
                "d_M wrt Ωₖ at 0",
                k -> comoving_transverse_distance(LCDM(67.0, 0.315, k), 1.5),
                0.0,
            ),
            (
                "d_M wrt Ωₖ at 0.1",
                k -> comoving_transverse_distance(LCDM(67.0, 0.315, k), 1.5),
                0.1,
            ),
            ("V wrt Ωₖ at 0", k -> comoving_volume(LCDM(67.0, 0.315, k), 1.5), 0.0),
            ("age wrt Ωₘ", om -> age(FlatLCDM(67.0, om), 0.5), 0.315),
            ("lookback wrt Ωₘ", om -> lookback_time(FlatLCDM(67.0, om), 1.5), 0.315),
            ("distmod wrt Ωₘ", om -> distmod(FlatLCDM(67.0, om), 1.5), 0.315),
            ("d_L wrt z", z -> luminosity_distance(FlatLCDM(67.0, 0.315), z), 1.0),
            ("d_L wrt z at 0", z -> luminosity_distance(FlatLCDM(67.0, 0.315), z), 0.0),
            (
                "d_L wrt Ωₘ, quantity H₀",
                om -> ustrip(luminosity_distance(FlatLCDM(H0Q, om), 1.5)),
                0.315,
            ),
        )
        for (name, f, x) in cases
            @testset "$name" begin
                @test deriv_agree(f, x)
            end
        end
        # Mooncake forward mode spot check.
        f = om -> comoving_radial_distance(FlatLCDM(67.0, om), 1.5)
        @test isapprox(
            DI.derivative(f, MOON_FWD, 0.315),
            DI.derivative(f, FD, 0.315);
            rtol = 1.0e-8,
            atol = 1.0e-10,
        )
    end

    @testset "vector gradients" begin
        cases = (
            (
                "FlatLCDM d_L",
                θ -> luminosity_distance(FlatLCDM(θ[1], θ[2]), 1.5),
                [67.0, 0.315],
            ),
            (
                "FlatW0WaCDM d_L",
                θ -> luminosity_distance(FlatW0WaCDM(θ[1], θ[2], θ[3], θ[4]), 1.5),
                [67.0, 0.315, -0.9, 0.2],
            ),
            (
                "curved W0WaCDM d_L",
                θ -> luminosity_distance(W0WaCDM(θ[1], θ[2], θ[3], θ[4], θ[5]), 1.5),
                [67.0, 0.315, 0.1, -0.9, 0.2],
            ),
            (
                "FlatW0WaCDM age",
                θ -> age(FlatW0WaCDM(θ[1], θ[2], θ[3], θ[4]), 0.5),
                [67.0, 0.315, -0.9, 0.2],
            ),
            (
                "grid sum d_L",
                θ -> sum(luminosity_distance(solve(
                    FlatW0WaCDM(θ[1], θ[2], θ[3], θ[4]);
                    grid = GRID,
                ))),
                [67.0, 0.315, -0.9, 0.2],
            ),
        )
        for (name, f, x) in cases
            @testset "$name" begin
                @test grad_agree(f, x)
            end
        end
    end

    @testset "grid solutions and interpolation" begin
        @test deriv_agree(
            om -> sum(luminosity_distance(solve(FlatLCDM(67.0, om); grid = GRID))),
            0.315,
        )
        itp(om) = luminosity_distance(
            solve(FlatLCDM(67.0, om), SOLVER_ITP; grid = GRID),
            1.234,
        )
        @test deriv_agree(itp, 0.315)
        @test deriv_agree(
            z -> luminosity_distance(
                solve(FlatLCDM(67.0, 0.315), SOLVER_ITP; grid = GRID),
                z,
            ),
            1.234,
        )
    end

    @testset "inverse lookback time" begin
        c_flat = FlatLCDM(67.0, 0.315)
        t_flat = lookback_time(c_flat, 1.5)
        @test deriv_agree(t -> redshift_at_lookback_time(c_flat, t), t_flat)
        @test deriv_agree(h -> redshift_at_lookback_time(FlatLCDM(h, 0.315), t_flat), 67.0)
        c_curved = LCDM(67.0, 0.315, -0.1)
        t_curved = lookback_time(c_curved, 1.5)
        @test deriv_agree(t -> redshift_at_lookback_time(c_curved, t), t_curved)
        @test deriv_agree(
            k -> redshift_at_lookback_time(LCDM(67.0, 0.315, k), t_curved),
            -0.1,
        )
    end

    @testset "w and E derivatives" begin
        f_w0 = w0 -> w(FlatWCDM(67.0, 0.3, w0), 0.5)
        @test deriv_agree(f_w0, -0.8)
        @test DI.derivative(f_w0, FD, -0.8) ≈ 1.0
        @test deriv_agree(w0 -> E(FlatWCDM(67.0, 0.3, w0), 0.5), -0.8)
        h_wa = wa -> w(FlatW0WaCDM(67.0, 0.3, -0.9, wa), 0.5)
        @test deriv_agree(h_wa, 0.2)
        @test DI.derivative(h_wa, FD, 0.2) ≈ 0.5 / (1 + 0.5)
    end

    @testset "all builders, scalar and grid" begin
        builders = (
            ("FlatLCDM Ωₘ", v -> FlatLCDM(67.0, v), 0.315),
            ("FlatLCDM H₀", v -> FlatLCDM(v, 0.315), 67.0),
            ("FlatWCDM w0", v -> FlatWCDM(67.0, 0.315, v), -0.9),
            ("FlatW0WaCDM wa", v -> FlatW0WaCDM(67.0, 0.315, -0.9, v), 0.2),
            ("LCDM Ωₖ", v -> LCDM(67.0, 0.315, v), 0.1),
            ("WCDM Ωₖ", v -> WCDM(67.0, 0.315, v, -0.9), -0.1),
            ("W0WaCDM Ωₘ", v -> W0WaCDM(67.0, v, -0.1, -0.9, 0.2), 0.315),
        )
        for (name, build, x0) in builders
            @testset "$name scalar" begin
                @test deriv_agree(v -> luminosity_distance(build(v), 1.5), x0)
            end
            @testset "$name grid" begin
                @test deriv_agree(
                    v -> sum(luminosity_distance(solve(build(v); grid = GRID))),
                    x0,
                )
            end
        end
    end
end

# ForwardDiff-only cases that Mooncake cannot reach (adaptive QuadGK,
# Dual-tag preservation). Driven through DI.AutoForwardDiff where possible.
dualf(x, _) = ForwardDiff.Dual(x, 1.0)

@testset "ForwardDiff-only propagation" begin
    # Dual tags survive integrate's output, including at z = 0.
    c_w0 = FlatWCDM(67.0, ForwardDiff.Dual(0.315), -0.9)
    @test comoving_radial_distance(c_w0, 0.0) ≈ 0.0
    @test comoving_radial_distance(c_w0, 0.0) isa ForwardDiff.Dual
    @test all(x -> x isa ForwardDiff.Dual, comoving_radial_distance.(c_w0, [0.0, 0.1]))
    c_wa = FlatW0WaCDM(67.0, 0.315, -0.9, ForwardDiff.Dual(0.2))
    @test comoving_radial_distance(c_wa, 0.0) isa ForwardDiff.Dual
    @test Hubble.integrate(dualf, 0.0, 1.0, nothing, Integrals.GaussLegendre(; n = 3)) isa
        ForwardDiff.Dual

    # Through non-default solver algorithms, including adaptive QuadGK.
    build(θ) = FlatW0WaCDM(θ[1], θ[2], θ[3], θ[4])
    θ0 = [67.0, 0.315, -0.9, 0.2]
    solved(θ, alg) = solve(
        build(θ),
        BackgroundSolver(; integrator = alg, age_integrator = alg);
        grid = [0.5, 1.3],
    )
    quantities = (
        (
            sol -> last(comoving_radial_distance(sol)),
            θ -> comoving_radial_distance(build(θ), 1.3),
        ),
        (sol -> first(age(sol)), θ -> age(build(θ), 0.5)),
    )
    tight = (; reltol = 1.0e-13, abstol = 0.0)
    algs = (
        Integrals.GaussLegendre(; n = 80),
        (QuadGKJL(), tight),
        Integrals.GaussLegendre(; n = 60),
    )
    for (q, plain) in quantities
        g0 = DI.gradient(plain, FD, θ0)
        for alg in algs
            @test DI.gradient(θ -> q(solved(θ, alg)), FD, θ0) ≈ g0 rtol = 1.0e-8
        end
    end
end

const FIXED_SOLVER = BackgroundSolver()

@testset "Enzyme reverse mode with precomputed quadrature" begin
    # Construct the grid locally so the returned solution owns its grid under Enzyme.
    for f in (
            om -> comoving_radial_distance(FlatLCDM(67.0, om), 1.5),
            om -> age(FlatLCDM(67.0, om), 0.5),
            z -> luminosity_distance(FlatLCDM(67.0, 0.315), z),
            om -> sum(luminosity_distance(solve(
                FlatLCDM(67.0, om),
                FIXED_SOLVER;
                grid = collect(range(0.0, 2.0; length = 65)),
            ))),
            om -> sum(lookback_time(solve(
                FlatLCDM(67.0, om),
                FIXED_SOLVER;
                grid = collect(range(0.0, 2.0; length = 65)),
            ))),
            om -> sum(age(solve(
                FlatLCDM(67.0, om),
                FIXED_SOLVER;
                grid = collect(range(0.0, 2.0; length = 65)),
            ))),
            om -> sum(luminosity_distance(solve(
                FlatLCDM(67.0, om);
                grid = collect(range(0.0, 2.0; length = 65)),
            ))),
        )
        @test only(Enzyme.gradient(Enzyme.Reverse, f, 0.315)) ≈
            ForwardDiff.derivative(f, 0.315)
    end

    # Documented runtime-activity workflow for a shared constant grid.
    shared_loss(om) = sum(luminosity_distance(solve(FlatLCDM(67.0, om); grid = GRID)))
    @test only(Enzyme.gradient(
        Enzyme.set_runtime_activity(Enzyme.Reverse),
        shared_loss,
        0.315,
    )) ≈
        ForwardDiff.derivative(shared_loss, 0.315)

    # Curved multi-parameter cosmology gradient.
    curved_loss(θ) = luminosity_distance(W0WaCDM(θ[1], θ[2], θ[3], θ[4], θ[5]), 1.5)
    θ_curved = [67.0, 0.315, 0.1, -0.9, 0.2]
    @test only(Enzyme.gradient(Enzyme.Reverse, curved_loss, θ_curved)) ≈
        ForwardDiff.gradient(curved_loss, θ_curved)
end
