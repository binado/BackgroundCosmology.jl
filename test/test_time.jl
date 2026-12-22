using ForwardDiff
using Hubble
using QuadGK
using Test

# Closed form for flat ΛCDM: t(a) = 2 / (3 H₀ √ΩΛ) · asinh(√(ΩΛ/Ωₘ) a^{3/2}).
function lcdm_age_gyr(H₀, Ωₘ, z)
    ΩΛ = 1 - Ωₘ
    a = inv(1 + z)
    hubble_time_gyr = Hubble._hubble_time_gyr(H₀)
    return hubble_time_gyr * 2 / (3 * sqrt(ΩΛ)) * asinh(sqrt(ΩΛ / Ωₘ) * a^(3 / 2))
end

@testset "age matches the flat ΛCDM closed form" begin
    for (h0, om) in ((67.0, 0.315), (70.0, 0.3), (73.0, 0.25))
        c = FlatLCDM(h0, om)
        for z in (0.0, 0.1, 1.0, 5.0, 20.0, 1000.0)
            @test age(c, z) ≈ lcdm_age_gyr(h0, om, z) rtol = 1.0e-10
        end
    end
    # Sanity against the known number: ~13.8 Gyr for Planck-like parameters.
    @test 13.5 < age(cosmology()) < 14.0
    @test age(cosmology()) == age(cosmology(), 0.0)
end

@testset "Milne age" begin
    c = LCDM(70.0, 0.0, 1.0)
    hubble_time_gyr = Hubble._hubble_time_gyr(70.0)
    for z in (0.0, 0.5, 5.0, 1000.0)
        @test age(c, z) ≈ hubble_time_gyr / (1 + z) rtol = 1.0e-13
    end
end

@testset "curved ages against adaptive QuadGK" begin
    for c in CURVED_MODELS, z in (0.0, 1.0, 20.0)
        reference, _ = quadgk(
            a -> inv(a * E(c, inv(a) - 1)),
            0.0,
            inv(1 + z);
            rtol = 1.0e-13,
        )
        hubble_time_gyr = Hubble._hubble_time_gyr(H₀(c))
        @test age(c, z) ≈ hubble_time_gyr * reference rtol = 1.0e-10
    end
end

@testset "lookback_time" begin
    for c in ALL_MODELS
        @test lookback_time(c, 0.0) == 0.0
        @test lookback_time(c, 0) == 0.0
        zs = (0.1, 0.5, 1.0, 3.0)
        lb = [lookback_time(c, z) for z in zs]
        @test issorted(lb)
        for z in zs
            @test lookback_time(c, z) + age(c, z) ≈ age(c, 0) rtol = 1.0e-13
        end
        @test lookback_time(c, 20.0) < age(c, 0)
    end
end

@testset "age is differentiable" begin
    for (build, x0) in (
            (v -> FlatLCDM(67.0, v), 0.315),
            (v -> FlatLCDM(v, 0.315), 67.0),
            (v -> FlatWCDM(67.0, 0.315, v), -0.9),
            (v -> FlatW0WaCDM(67.0, 0.315, -0.9, v), 0.2),
            (v -> LCDM(67.0, 0.315, v), -0.1),
        )
        f = v -> lookback_time(build(v), 1.5)
        d = ForwardDiff.derivative(f, x0)
        h = 1.0e-6
        @test isfinite(d)
        @test d ≈ (f(x0 + h) - f(x0 - h)) / (2h) rtol = 1.0e-6
    end
end

@testset "Hubble time" begin
    @test hubble_time(FlatLCDM(70.0, 0.3)) ≈ 13.96846030972556
    @test ForwardDiff.derivative(h -> hubble_time(FlatLCDM(h, 0.3)), 70.0) ≈
        -hubble_time(FlatLCDM(70.0, 0.3)) / 70.0
end

@testset "inverse lookback time at small Ωₘ" begin
    for om in (1.0e-3, 1.0e-5, 1.0e-6, 1.0e-10, 1.0e-16)
        c = FlatLCDM(70.0, om)
        @test redshift_at_lookback_time(c, lookback_time(c, 0.5)) ≈ 0.5 rtol = 1.0e-8
        @test redshift_at_lookback_time(c, 1.0e-300) >= 0
    end
end

@testset "inverse lookback time failures" begin
    for h in (-70.0, 0.0, NaN)
        @test_throws DomainError redshift_at_lookback_time(FlatLCDM(h, 0.3), 1.0)
    end
    # De Sitter has no Big Bang.
    @test_throws "failed to converge" redshift_at_lookback_time(FlatLCDM(70.0, 0.0), 5.0)
end

@testset "inverse lookback time solver" begin
    # Ωₘ = 1 starts at the root, so the derivative comes only from the final correction.
    f = om -> redshift_at_lookback_time(FlatLCDM(70.0, om), 5.0)
    h = 1.0e-5
    @test ForwardDiff.derivative(f, 1.0) ≈ (f(1 + h) - f(1 - h)) / (2h) rtol = 1.0e-6
    # Unsafeguarded Newton steps do not converge here.
    c = W0WaCDM(70.0, 0.01, 0.0, -0.2, 1.5)
    @test redshift_at_lookback_time(c, lookback_time(c, 100.0)) ≈ 100.0 rtol = 1.0e-8
end

@testset "inverse lookback time" begin
    for c in (ALL_MODELS..., FlatLCDM(70.0, 1.0), LCDM(70.0, 0.0, 1.0), FlatLCDM(70.0, 1.2))
        @test redshift_at_lookback_time(c, 0) == 0
        @test redshift_at_lookback_time(c, age(c)) == Inf
        @test redshift_at_lookback_time(c, age(c) + 1) == Inf
        @test redshift_at_lookback_time(c, Inf) == Inf
        @test_throws DomainError redshift_at_lookback_time(c, -0.1)
        @test_throws DomainError redshift_at_lookback_time(c, NaN)
        for z in (0.001, 0.5, 3.0, 20.0, 1000.0)
            t = lookback_time(c, z)
            @test redshift_at_lookback_time(c, t) ≈ z rtol = 1.0e-8
        end
        z = 1.5
        t = lookback_time(c, z)
        @test ForwardDiff.derivative(t -> redshift_at_lookback_time(c, t), t) ≈
            (1 + z) * E(c, z) / hubble_time(c) rtol = 1.0e-9
    end

    for build in (
            h -> FlatLCDM(h, 0.315),
            h -> LCDM(h, 0.315, -0.1),
            h -> W0WaCDM(h, 0.315, 0.1, -0.9, 0.2),
        )
        c = build(70.0)
        z = 1.5
        t = lookback_time(c, z)
        @test ForwardDiff.derivative(h -> redshift_at_lookback_time(build(h), t), 70.0) ≈
            (1 + z) * E(c, z) / hubble_time(c) * t / 70.0 rtol = 1.0e-9
        @test abs(ForwardDiff.derivative(
            h -> redshift_at_lookback_time(build(h), lookback_time(build(h), z)),
            70.0,
        )) <
            1.0e-9
    end
    for (build, x) in (
            (v -> LCDM(70.0, 0.315, v), 0.1),
            (v -> FlatW0WaCDM(70.0, 0.315, -0.9, v), 0.2),
        )
        z = 1.5
        t = lookback_time(build(x), z)
        f = v -> redshift_at_lookback_time(build(v), t)
        h = 1.0e-5
        @test ForwardDiff.derivative(f, x) ≈ (f(x + h) - f(x - h)) / (2h) rtol = 1.0e-6
    end
end
