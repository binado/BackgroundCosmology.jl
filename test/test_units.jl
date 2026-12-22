using DataInterpolations: CubicHermiteSpline
using DynamicQuantities: @u_str, @us_str, DimensionError, RealQuantity, dimension, ustrip
using ForwardDiff: derivative

const HUBBLE_UNITS = us"km/s/Constants.Mpc"
const MPC = us"Constants.Mpc"
const GYR = us"Gyr"

# The quantity, or vector of quantities, `q` is `plain` in exactly the symbolic `unit`.
function is_quantity(q, plain, unit)
    return all(x -> dimension(x) == dimension(unit), q) && ustrip.(q) ≈ plain
end

# A module that loads nothing but this package can write a quantity `H₀`.
module UsesReexport
    using BackgroundCosmology
    const c = FlatLCDM(70.0us"km/s/Constants.Mpc", 0.3)
end

const UNIT_OBSERVABLES = (
    (hubble_parameter, HUBBLE_UNITS),
    (comoving_radial_distance, MPC),
    (comoving_transverse_distance, MPC),
    (angular_diameter_distance, MPC),
    (luminosity_distance, MPC),
    (comoving_volume, MPC^3),
    (comoving_volume_element, MPC^3),
    (lookback_time, GYR),
    (age, GYR),
)

const UNIT_MODELS = [
    (; Ωₖ..., de...)
    for Ωₖ in ((;), (; Ωₖ = 0.1), (; Ωₖ = -0.1))
    for de in ((;), (; w0 = -0.9), (; w0 = -0.9, wa = 0.2))
]

@testset "Units" begin
    @testset "observables, $model" for model in UNIT_MODELS
        plain = cosmology(; H₀ = 70.0, model...)
        c = cosmology(; H₀ = 70.0HUBBLE_UNITS, model...)
        @test is_quantity(hubble_distance(c), hubble_distance(plain), MPC)
        for (f, unit) in UNIT_OBSERVABLES, z in (0.0, 0.5, 3.0)
            @test is_quantity(f(c, z), f(plain, z), unit)
        end
        for f in (E, w, distmod)
            @test f(c, 0.5) isa Float64
            @test f(c, 0.5) ≈ f(plain, 0.5)
        end

        grid = [0.0, 0.5, 1.0, 3.0]
        alg = BackgroundSolver(interpolator = CubicHermiteSpline)
        sol, plain_sol = solve(c, alg; grid), solve(plain, alg; grid)
        @test is_quantity(sol.age_today, plain_sol.age_today, GYR)
        for (f, unit) in UNIT_OBSERVABLES
            for z in ((), (0.7,), ([0.2, 2.0],))
                @test is_quantity(f(sol, z...), f(plain_sol, z...), unit)
            end
        end
        for f in (E, w, distmod), z in ((), (0.7,), ([0.2, 2.0],))
            @test eltype(f(sol, z...)) == Float64
            @test f(sol, z...) ≈ f(plain_sol, z...)
        end
    end

    @testset "constructors" begin
        si = 70.0 * 1000 / BackgroundCosmology.METERS_PER_MPC
        for h in (70.0HUBBLE_UNITS, 70.0u"km/s/Constants.Mpc", si * u"s^-1", si * us"s^-1")
            for c in (
                    FlatLCDM(h, 0.3),
                    FlatWCDM(h, 0.3, -0.9),
                    FlatW0WaCDM(h, 0.3, -0.9, 0.2),
                    LCDM(h, 0.3, 0.1),
                    WCDM(h, 0.3, 0.1, -0.9),
                    W0WaCDM(h, 0.3, 0.1, -0.9, 0.2),
                    LCDM(h, 0.3, BackgroundCosmology.Curved(0.1)),
                    cosmology(; H₀ = h),
                    cosmology((; H₀ = h, Ωₘ = 0.3, extra = 1)),
                    cosmology(W0WaCDM, (; H₀ = h, Ωₘ = 0.3, Ωₖ = 0.1, w0 = -0.9, wa = 0.2)),
                    FlatLCDM((; H₀ = h, Ωₘ = 0.3)),
                )
                @test is_quantity(H₀(c), 70.0, HUBBLE_UNITS)
            end
        end
        for h in (70.0u"km/s", 70.0us"Constants.Mpc", 70.0u"1")
            @test_throws DimensionError FlatLCDM(h, 0.3)
            @test_throws DimensionError FlatWCDM(h, 0.3, -0.9)
            @test_throws DimensionError FlatW0WaCDM(h, 0.3, -0.9, 0.2)
        end
    end

    @testset "hubble_constant_si" begin
        si = hubble_constant_si(70.0)
        for h in (70.0HUBBLE_UNITS, 70.0u"km/s/Constants.Mpc", si * us"s^-1")
            for q in (h, RealQuantity(h))
                @test is_quantity(hubble_constant_si(q), si, us"s^-1")
            end
        end
        @test_throws DimensionError hubble_constant_si(70.0u"km/s")
        @test_throws DimensionError hubble_constant_si(RealQuantity(70.0u"km/s"))
    end

    @testset "re-exported us\"...\"" begin
        @test is_quantity(H₀(UsesReexport.c), 70.0, HUBBLE_UNITS)
    end

    @testset "inference" begin
        c = cosmology(; H₀ = 70.0HUBBLE_UNITS, Ωₖ = 0.1)
        @inferred FlatLCDM(70.0HUBBLE_UNITS, 0.3)
        @inferred luminosity_distance(c, 1.0)
        @inferred comoving_volume_element(c, 1.0)
        @inferred age(c)
        @inferred distmod(c, 1.0)
        @inferred solve(c; grid = [0.0, 1.0])
    end

    @testset "ForwardDiff" begin
        c = cosmology(; H₀ = 70.0HUBBLE_UNITS, Ωₖ = 0.1)
        plain = cosmology(; H₀ = 70.0, Ωₖ = 0.1)
        for f in (luminosity_distance, lookback_time, comoving_volume)
            @test derivative(z -> ustrip(f(c, z)), 1.0) ≈ derivative(z -> f(plain, z), 1.0)
            @test derivative(h -> ustrip(f(FlatLCDM(h * HUBBLE_UNITS, 0.3), 1.0)), 70.0) ≈
                derivative(h -> f(FlatLCDM(h, 0.3), 1.0), 70.0)
        end
        @test luminosity_distance(plain, 1.0) isa Float64
        @test age(plain) isa Float64
    end
end
