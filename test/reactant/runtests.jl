using Hubble
using Reactant
using Test

Reactant.set_default_backend("cpu")

# Curvature of both signs, large enough that high redshifts leave the series of the
# curvature functions for their closed forms while low ones stay in it.
const MODELS = (
    (FlatLCDM, (H₀ = 67.0, Ωₘ = 0.315)),
    (FlatWCDM, (H₀ = 67.0, Ωₘ = 0.315, w0 = -0.9)),
    (FlatW0WaCDM, (H₀ = 67.0, Ωₘ = 0.315, w0 = -0.9, wa = 0.2)),
    (LCDM, (H₀ = 67.0, Ωₘ = 0.315, Ωₖ = 0.3)),
    (WCDM, (H₀ = 67.0, Ωₘ = 0.315, Ωₖ = -0.3, w0 = -0.9)),
    (W0WaCDM, (H₀ = 67.0, Ωₘ = 0.315, Ωₖ = -0.1, w0 = -0.9, wa = 0.2)),
)
const QUANTITIES = (
    E,
    hubble_parameter,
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

scalar_quantities(c, z) = map(f -> f(c, z), QUANTITIES)
changed_parameters(h) = map(x -> 0.95 * x, h)
function grid_quantities(c, z)
    sol = solve(c; grid = z)
    return (;
        comoving_distance = comoving_radial_distance(sol),
        luminosity_distance = luminosity_distance(sol),
        volume_element = comoving_volume_element(sol, z),
        volume = comoving_volume(sol),
        age = age(sol),
    )
end
host_grid(c) = grid_quantities(c, [0.0, 0.1, 0.2])
function distances_only(c, z)
    sol = solve(c, BackgroundSolver(; lookback = false); grid = z)
    return (; distance = luminosity_distance(sol))
end
function constructor_values(C, h, z)
    extra = (; h..., ignored = 1.0)
    return (
        E(cosmology(; h...), z),
        E(cosmology(h), z),
        E(cosmology(C, extra), z),
        E(C(extra), z),
    )
end

function test_scalars(actual, expected)
    for (a, b) in zip(actual, expected)
        @test isapprox(Float64(a), b; rtol = 1.0e-12, atol = 0.0)
    end
    return
end

function test_grid(actual, expected)
    @test keys(actual) == keys(expected)
    for key in keys(expected)
        @test all(isapprox.(Array(actual[key]), expected[key]; rtol = 1.0e-12, atol = 0.0))
    end
    return
end

@testset "Reactant (Julia $VERSION, Reactant $(pkgversion(Reactant)))" begin
    @testset "constructors and scalar quantities" begin
        for (C, h) in MODELS
            c = cosmology(h)
            h_ra = Reactant.to_rarray(h; track_numbers = true)
            c_ra = Reactant.to_rarray(c; track_numbers = true)
            @test cosmology(; h_ra...) isa C
            z_ra = Reactant.to_rarray(0.5; track_numbers = true)
            constructors = @compile constructor_values(C, h_ra, z_ra)
            test_scalars(constructors(C, h_ra, z_ra), constructor_values(C, h, 0.5))

            # Plain Julia redshifts are static; wrapped numbers vary at runtime.
            static_z = @compile scalar_quantities(c_ra, 0.5)
            test_scalars(static_z(c_ra, 0.5), scalar_quantities(c, 0.5))
            dynamic_z = @compile scalar_quantities(c_ra, z_ra)
            for z in (0.0, 0.1, 0.5, 2.0, 20.0)
                input_z = Reactant.to_rarray(z; track_numbers = true)
                test_scalars(dynamic_z(c_ra, input_z), scalar_quantities(c, z))
            end

            changed_h = changed_parameters(h)
            changed_c = cosmology(changed_h)
            changed_ra = Reactant.to_rarray(changed_c; track_numbers = true)
            changed_h_ra = Reactant.to_rarray(changed_h; track_numbers = true)
            test_scalars(dynamic_z(changed_ra, z_ra), scalar_quantities(changed_c, 0.5))
            test_scalars(static_z(changed_ra, 0.5), scalar_quantities(changed_c, 0.5))
            test_scalars(
                constructors(C, changed_h_ra, z_ra),
                constructor_values(C, changed_h, 0.5),
            )
        end
    end

    @testset "grid quantities" begin
        for (_, h) in MODELS
            c = cosmology(h)
            c_ra = Reactant.to_rarray(c; track_numbers = true)
            for z in (
                    [0.0],
                    [2.0],
                    collect(range(0.0, 20.0; length = 1025)),
                    [0.1, 0.2, 0.5],
                )
                z_ra = Reactant.to_rarray(z)
                compiled = @compile grid_quantities(c_ra, z_ra)
                test_grid(compiled(c_ra, z_ra), grid_quantities(c, z))
                changed_z = z .* 0.9
                changed_c = cosmology(changed_parameters(h))
                changed_ra = Reactant.to_rarray(changed_c; track_numbers = true)
                test_grid(
                    compiled(changed_ra, Reactant.to_rarray(changed_z)),
                    grid_quantities(changed_c, changed_z),
                )
            end
            # A regular host grid remains accepted with traced cosmology parameters.
            compiled = @compile host_grid(c_ra)
            test_grid(compiled(c_ra), host_grid(c))
        end
    end

    @testset "skipped integral" begin
        c = cosmology(last(last(MODELS)))
        z = collect(range(0.0, 2.0; length = 101))
        c_ra = Reactant.to_rarray(c; track_numbers = true)
        z_ra = Reactant.to_rarray(z)
        compiled = @compile distances_only(c_ra, z_ra)
        test_grid(compiled(c_ra, z_ra), distances_only(c, z))
    end

    @testset "traced quadrature rule" begin
        function with_rule(c, nodes, weights, z)
            traced_rule = Hubble.FixedRule(nodes, weights)
            solver = BackgroundSolver(;
                integrator = traced_rule,
                age_integrator = traced_rule,
            )
            sol = solve(c, solver; grid = z)
            return (; distance = comoving_radial_distance(sol), age = age(sol))
        end
        c = cosmology()
        rule = Hubble.GaussLegendreRule(8)
        z = [0.1, 0.5, 1.0]
        args = (
            Reactant.to_rarray(c; track_numbers = true),
            Reactant.to_rarray(rule.nodes),
            Reactant.to_rarray(rule.weights),
            Reactant.to_rarray(z),
        )
        compiled = @compile with_rule(args...)
        test_grid(compiled(args...), with_rule(c, rule.nodes, rule.weights, z))
    end

    @testset "host grids and rules are still validated" begin
        # The extension skips value validation only for traced real arrays.
        c = cosmology()
        @test_throws ArgumentError solve(c; grid = [0.2, 0.1])
        @test_throws ArgumentError solve(c; grid = [0.0, -0.1])
        @test_throws ArgumentError solve(c; grid = Float64[])

        @test_throws ArgumentError Hubble.FixedRule([2.0], [2.0])
        @test_throws ArgumentError Hubble.FixedRule([0.0], [1.0])
        simpson = Hubble.FixedRule([-1.0, 0.0, 1.0], [1, 4, 1] ./ 3)
        @test_throws ArgumentError BackgroundSolver(; age_integrator = simpson)

        # Traced FixedRules still enforce length and real element types.
        @test_throws ArgumentError @compile Hubble.FixedRule(
            Reactant.to_rarray([0.0]),
            Reactant.to_rarray([1.0, 1.0]),
        )
        @test_throws ArgumentError @compile Hubble.FixedRule(
            Reactant.to_rarray(Float64[]),
            Reactant.to_rarray(Float64[]),
        )
        @test_throws ArgumentError @compile Hubble.FixedRule(
            Reactant.to_rarray(ComplexF64[0.0]),
            Reactant.to_rarray([2.0]),
        )
    end

    @testset "grid tracing scales with array operations" begin
        c = Reactant.to_rarray(cosmology(; Ωₖ = 0.1); track_numbers = true)
        small = Reactant.to_rarray(collect(range(0.0, 2.0; length = 9)))
        large = Reactant.to_rarray(collect(range(0.0, 2.0; length = 1025)))
        small_ir = string(@code_hlo optimize = false grid_quantities(c, small))
        large_ir = string(@code_hlo optimize = false grid_quantities(c, large))
        small_ops = count("stablehlo.", small_ir)
        large_ops = count("stablehlo.", large_ir)
        @test small_ops > 0
        @test large_ops <= 2small_ops
    end
end
