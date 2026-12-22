using QuadGK
using Test
using ForwardDiff
using BackgroundCosmology
using BackgroundCosmology:
    Curved,
    Flat,
    METERS_PER_MPC,
    _de_density_ratio,
    _sinhc,
    _volume_factor,
    hubble_constant_si

const FLAT_MODELS = (
    FlatLCDM(67.0, 0.315),
    FlatWCDM(67.0, 0.315, -0.9),
    FlatW0WaCDM(67.0, 0.315, -0.9, 0.2),
)
# Open and closed, for every dark-energy model.
const CURVED_MODELS = (
    LCDM(67.0, 0.315, 0.1),
    LCDM(67.0, 0.315, -0.1),
    WCDM(67.0, 0.315, 0.3, -0.9),
    WCDM(67.0, 0.315, -0.3, -0.9),
    W0WaCDM(67.0, 0.315, 0.1, -0.9, 0.2),
    W0WaCDM(67.0, 0.315, -0.1, -0.9, 0.2),
)
const ALL_MODELS = (FLAT_MODELS..., CURVED_MODELS...)

# d_M from d_c, written out directly (accurate here since no model has Ωₖ near zero).
function reference_transverse(c, d_c)
    k, d_h = Ωₖ(c), hubble_distance(c)
    k == 0 && return d_c
    r = sqrt(abs(k))
    return d_h / r * (k > 0 ? sinh : sin)(r * d_c / d_h)
end

@testset "SI conversions use the LAL megaparsec" begin
    # LALConstants.h: #define LAL_PC_SI 3.085677581491367278913937957796471611e16
    # 1 Mpc is that parsec times 1e6. The same digits with the exponent shifted are
    # astrogwb's MPC_IN_METERS, and Float64(LAL_PC_SI) * 1e6 is that literal's Float64.
    # METERS_PER_MPC used to be the truncation 3.085677581e22, about 1.6e-10 relative
    # low. Default `≈` (rtol ~ 1e-8) still passes against that truncation, so pin bits.
    lal_pc_si = 3.085677581491367278913937957796471611e16
    lal_mpc = lal_pc_si * 1.0e6
    @test METERS_PER_MPC === lal_mpc
    @test METERS_PER_MPC === 3.085677581491367278913937957796471611e22
    @test METERS_PER_MPC != 3.085677581e22
    @test hubble_constant_si(70.0) === 70.0 * 1000.0 / lal_mpc
    @test hubble_constant_si(70) isa Float64

    # Already matched LAL; kept here so a later edit cannot drift them quietly.
    # LAL_C_SI is 299792458 m/s. LAL_YRJUL_SI is the Julian year, 31557600 s.
    @test BackgroundCosmology.SPEED_OF_LIGHT_KM_S === 299792458.0 / 1000
    @test BackgroundCosmology.SECONDS_PER_GYR === 31557600.0 * 1.0e9
    @test BackgroundCosmology._hubble_time_gyr(70.0) ===
        lal_mpc / (1000 * 70.0) / (31557600.0 * 1.0e9)
end

@testset "basic cosmology helpers" begin
    c = FlatLCDM(67.0, 0.315)
    @test H₀(c) == 67.0
    @test Ωₘ(c) == 0.315

    @test E(c, 0.0) ≈ 1.0
    @test hubble_parameter(c, 0.0) ≈ 67.0
    @test hubble_parameter(c, 1.0) ≈ 67.0 * E(c, 1.0)
    @test comoving_radial_distance(c, 0.0) ≈ 0.0

    # d_h = c / H₀ in Mpc (speed of light in km/s over H₀ in km/s/Mpc).
    @test hubble_distance(c) ≈ 299792.458 / 67.0

    z = [0.0, 0.1, 0.2]
    d_l = luminosity_distance.(c, z)
    @test d_l[1] ≈ 0.0
    @test d_l[3] > d_l[2] > d_l[1]
end

@testset "distance relations" begin
    for c in ALL_MODELS
        for z in (0.1, 1.0, 3.0)
            d_c = comoving_radial_distance(c, z)
            d_M = comoving_transverse_distance(c, z)
            @test d_M ≈ reference_transverse(c, d_c) rtol = 1.0e-13
            @test luminosity_distance(c, z) ≈ (1 + z) * d_M
            @test angular_diameter_distance(c, z) ≈ d_M / (1 + z)
            @test luminosity_distance(c, z) ≈ (1 + z)^2 * angular_diameter_distance(c, z)
            @test distmod(c, z) ≈ 5 * log10(luminosity_distance(c, z)) + 25
            @test comoving_volume_element(c, z) ≈ hubble_distance(c) * d_M^2 / E(c, z)
        end
    end
    for c in FLAT_MODELS, z in (0.1, 1.0, 3.0)
        d_c = comoving_radial_distance(c, z)
        @test comoving_transverse_distance(c, z) == d_c
        @test comoving_volume(c, z) == 4π / 3 * d_c^3
        @test E(c, z) == sqrt(Ωₘ(c) * (1 + z)^3 + (1 - Ωₘ(c)) * _de_density_ratio(c, z))
    end
    # Open models have larger transverse distances than radial ones, closed smaller.
    for c in CURVED_MODELS
        d_c, d_M = comoving_radial_distance(c, 2.0), comoving_transverse_distance(c, 2.0)
        @test Ωₖ(c) > 0 ? d_M > d_c : d_M < d_c
    end

    # Hand-checkable low-redshift limit: d_c ≈ c z / H₀ · (1 - (1 + q0) z / 2 ...).
    c = FlatLCDM(70.0, 0.3)
    @test luminosity_distance(c, 1.0e-4) ≈ 299792.458 / 70.0 * 1.0e-4 rtol = 1.0e-3

    # The volume element is the derivative of the volume out to z, per steradian.
    for c in ALL_MODELS, z in (0.8, 5.0)
        h = 1.0e-5
        dVdz = (comoving_volume(c, z + h) - comoving_volume(c, z - h)) / (2h)
        @test dVdz ≈ 4π * comoving_volume_element(c, z) rtol = 1.0e-7
    end
end

@testset "curvature functions" begin
    S(y) = y > 0 ? sinh(sqrt(y)) / sqrt(y) : y < 0 ? sin(sqrt(-y)) / sqrt(-y) : one(y)
    V(y) = y == 0 ? one(y) / 3 : (S(4y) - 1) / (2y)
    # Both sides of the series switches, at |y| = 1 for S and |y| = 1/4 for V.
    switches = (0.25, 1.0)
    near = [
        s * x * f
        for x in switches
        for s in (-1, 1)
        for f in (1 - 1.0e-12, 1.0, 1 + 1.0e-12)
    ]
    for y in [
            near
            -30.0
            -5.0
            -0.5
            -1.0e-3
            -1.0e-12
            0.0
            1.0e-12
            1.0e-3
            0.5
            5.0
            30.0
        ]
        @test _sinhc(y) ≈ Float64(S(big(y))) rtol = 4.0e-15
        @test _volume_factor(y) ≈ Float64(V(big(y))) rtol = 4.0e-15
    end
    @test ForwardDiff.derivative(_sinhc, 0.0) ≈ 1 / 6
    @test ForwardDiff.derivative(_volume_factor, 0.0) ≈ 1 / 15
end

@testset "Milne universe closed form" begin
    c = LCDM(70.0, 0.0, 1.0)
    d_h = hubble_distance(c)
    for z in (0.1, 1.0, 5.0, 20.0)
        @test comoving_radial_distance(c, z) ≈ d_h * log1p(z) rtol = 1.0e-12
        @test comoving_transverse_distance(c, z) ≈ d_h * sinh(log1p(z)) rtol = 1.0e-12
    end
end

@testset "curved models at and around Ωₖ = 0" begin
    flat, zero_k = FlatLCDM(67.0, 0.315), LCDM(67.0, 0.315, 0.0)
    for f in (
            E,
            comoving_transverse_distance,
            comoving_volume,
            comoving_volume_element,
            age,
        )
        @test f(zero_k, 1.5) ≈ f(flat, 1.5) rtol = 1.0e-14
    end
    for f in (comoving_transverse_distance, luminosity_distance, comoving_volume)
        g(k) = f(LCDM(67.0, 0.315, k), 1.5)
        d = ForwardDiff.derivative(g, 0.0)
        h = 1.0e-5
        @test isfinite(d)
        @test d ≈ (g(h) - g(-h)) / (2h) rtol = 1.0e-7
    end
    # A bounce: E² < 0 at some redshift.
    @test_throws DomainError E(LCDM(67.0, 0.05, -0.3), 3.0)
end

@testset "cosmology construction" begin
    # Keyword constructor: the type follows the keywords that are given.
    @test cosmology(; H₀ = 67.0, Ωₘ = 0.315) == FlatLCDM(67.0, 0.315)
    @test cosmology(; H₀ = 67.0, Ωₘ = 0.315, w0 = -0.9) == FlatWCDM(67.0, 0.315, -0.9)
    @test cosmology(; H₀ = 67.0, Ωₘ = 0.315, w0 = -0.9, wa = 0.2) ==
        FlatW0WaCDM(67.0, 0.315, -0.9, 0.2)
    @test_throws ArgumentError cosmology(; wa = 0.2)
    @test cosmology() isa FlatLCDM{Float64, Float64}
    @test @inferred(cosmology(; H₀ = 67.0, Ωₘ = 0.315, w0 = -0.9)) isa FlatWCDM{Float64}

    # Curvature: only the presence of `Ωₖ` selects a curved model, not its value.
    @test cosmology(; H₀ = 67.0, Ωₘ = 0.315, Ωₖ = 0.1) === LCDM(67.0, 0.315, 0.1)
    @test cosmology(; H₀ = 67.0, Ωₘ = 0.315, Ωₖ = -0.1, w0 = -0.9) ===
        WCDM(67.0, 0.315, -0.1, -0.9)
    @test cosmology(; H₀ = 67.0, Ωₘ = 0.315, Ωₖ = 0.0, w0 = -0.9, wa = 0.2) ===
        W0WaCDM(67.0, 0.315, 0.0, -0.9, 0.2)
    @test LCDM(67.0, 0.315, Curved(0.1)) === LCDM(67.0, 0.315, 0.1)
    @test LCDM(67.0, 0.315, Flat()) === FlatLCDM(67.0, 0.315)
    @test FlatLCDM(67.0, 0.315) isa AbstractCosmology{Flat}
    @test LCDM(67.0, 0.315, 0.0) isa AbstractCosmology{<:Curved}
    @test Ωₖ(LCDM(67.0, 0.315, 0.1)) === 0.1
    @test Ωₖ(FlatLCDM(67.0, 0.315)) === 0.0
    @test @inferred(cosmology(; H₀ = 67.0, Ωₘ = 0.315, Ωₖ = 0.1)) isa LCDM{Curved{Float64}}
    for c in ALL_MODELS
        @inferred comoving_transverse_distance(c, 1.0)
        @inferred comoving_volume(c, 1.0)
    end

    # NamedTuple builders, used with sampler hyperparameters.
    h_lcdm = (H₀ = 67.0, Ωₘ = 0.315)
    @test cosmology(FlatLCDM, h_lcdm) == FlatLCDM(67.0, 0.315)
    @test FlatLCDM(h_lcdm) == FlatLCDM(67.0, 0.315)
    @test cosmology(h_lcdm) == FlatLCDM(67.0, 0.315)
    # Extra propagation keys in `h` are ignored by the cosmology builder.
    @test cosmology(FlatLCDM, (; h_lcdm..., Ξ₀ = 1.2, Ξₙ = 2.0)) == FlatLCDM(67.0, 0.315)

    h_w0 = (; h_lcdm..., w0 = -0.9)
    @test cosmology(FlatWCDM, h_w0) == FlatWCDM(67.0, 0.315, -0.9)
    @test cosmology(h_w0) == FlatWCDM(67.0, 0.315, -0.9)

    h_k = (; h_lcdm..., Ωₖ = 0.1, Ξ₀ = 1.2)
    @test cosmology(h_k) === LCDM(67.0, 0.315, 0.1)
    @test LCDM(h_k) === LCDM(67.0, 0.315, 0.1)
    @test FlatLCDM(h_k) === FlatLCDM(67.0, 0.315)
    @test_throws Exception LCDM(h_lcdm)
    @test cosmology((; h_k..., w0 = -0.9)) === WCDM(67.0, 0.315, 0.1, -0.9)
    @test WCDM((; h_k..., w0 = -0.9)) === WCDM(67.0, 0.315, 0.1, -0.9)
    @test cosmology((; h_k..., w0 = -0.9, wa = 0.2)) ===
        W0WaCDM(67.0, 0.315, 0.1, -0.9, 0.2)
    @test W0WaCDM((; h_k..., w0 = -0.9, wa = 0.2)) === W0WaCDM(67.0, 0.315, 0.1, -0.9, 0.2)

    h_cpl = (; h_w0..., wa = 0.2)
    @test cosmology(FlatW0WaCDM, h_cpl) == FlatW0WaCDM(67.0, 0.315, -0.9, 0.2)
    @test cosmology(h_cpl) == FlatW0WaCDM(67.0, 0.315, -0.9, 0.2)
end

@testset "dark-energy equation of state w" begin
    lcdm = FlatLCDM(67.0, 0.3)
    w0cdm = FlatWCDM(67.0, 0.3, -0.8)
    w0wacdm = FlatW0WaCDM(67.0, 0.3, -0.8, 0.3)
    for z in (0.0, 0.5, 1.0, 2.0)
        @test w(lcdm, z) ≈ -1.0
        @test w(w0cdm, z) ≈ -0.8
        @test w(w0wacdm, z) ≈ -0.8 + 0.3 * z / (1 + z)
    end
end

@testset "dark-energy density ratio" begin
    lcdm = FlatLCDM(67.0, 0.3)
    w0cdm = FlatWCDM(67.0, 0.3, -0.8)
    w0wacdm = FlatW0WaCDM(67.0, 0.3, -0.9, 0.2)
    for z in (0.1, 0.5, 1.0, 2.0, 5.0)
        @test _de_density_ratio(lcdm, z) ≈ 1.0
        # w0CDM closed form vs quadgk integral
        expected_w0, _ = quadgk(zp -> 3 * (1 + (-0.8)) / (1 + zp), 0.0, z; rtol = 1.0e-10)
        @test _de_density_ratio(w0cdm, z) ≈ exp(expected_w0) rtol = 1.0e-10
        # w0waCDM closed form vs quadgk integral
        expected_cpl, _ = quadgk(
            zp -> 3 * (1 + w(w0wacdm, zp)) / (1 + zp),
            0.0,
            z;
            rtol = 1.0e-10,
        )
        @test _de_density_ratio(w0wacdm, z) ≈ exp(expected_cpl) rtol = 1.0e-8
    end
end

@testset "comoving_radial_distance preserves AD tags at z=0" begin
    c_w0 = FlatWCDM(67.0, ForwardDiff.Dual(0.315), -0.9)
    @test comoving_radial_distance(c_w0, 0.0) ≈ 0.0
    @test comoving_radial_distance(c_w0, 0.0) isa ForwardDiff.Dual

    zs = [0.0, 0.1]
    r = comoving_radial_distance.(c_w0, zs)
    @test all(x -> x isa ForwardDiff.Dual, r)

    c_wa = FlatW0WaCDM(67.0, 0.315, -0.9, ForwardDiff.Dual(0.2))
    @test comoving_radial_distance(c_wa, 0.0) ≈ 0.0
    @test comoving_radial_distance(c_wa, 0.0) isa ForwardDiff.Dual
end

@testset "w preserves ForwardDiff derivatives" begin
    f_w0 = w0 -> w(FlatWCDM(67.0, 0.3, w0), 0.5)
    @test ForwardDiff.derivative(f_w0, -0.8) ≈ 1.0

    g_w0 = w0 -> E(FlatWCDM(67.0, 0.3, w0), 0.5)
    @test isfinite(ForwardDiff.derivative(g_w0, -0.8))
    @test ForwardDiff.derivative(g_w0, -0.8) != 0.0

    h_wa = wa -> w(FlatW0WaCDM(67.0, 0.3, -0.9, wa), 0.5)
    @test ForwardDiff.derivative(h_wa, 0.2) ≈ 0.5 / (1 + 0.5)
end

@testset "E(z) reduces to ΛCDM at w0=-1" begin
    lcdm = FlatLCDM(70.0, 0.3)
    w0cdm_lim = FlatWCDM(70.0, 0.3, -1.0)
    w0wacdm_lim = FlatW0WaCDM(70.0, 0.3, -1.0, 0.0)
    for z in (0.0, 0.1, 0.5, 2.0)
        @test E(lcdm, z) ≈ E(w0cdm_lim, z)
        @test E(lcdm, z) ≈ E(w0wacdm_lim, z)
    end
end

@testset "scalar distance path is pinned against adaptive QuadGK" begin
    # The fixed-order Gauss–Legendre rule replaced adaptive quadgk; order 40 is the
    # smallest order with margin below ~1e-12 relative up to z = 20 (32 misses it for
    # ΛCDM).
    for c in ALL_MODELS
        for z in (0.1, 1.0, 2.5, 10.0, 20.0)
            reference, _ = quadgk(x -> inv(E(c, x)), 0.0, z; rtol = 1.0e-13)
            @test comoving_radial_distance(c, z) ≈
                hubble_distance(c) * reference rtol = 1.0e-12
        end
    end
end

@testset "solution grid" begin
    z_grid = collect(LinRange(0.0, 20.0, 1025))

    # Grid and scalar paths are both Gauss–Legendre and agree to rounding error.
    for c in ALL_MODELS
        sol = solve(c; grid = z_grid)
        @test comoving_volume(sol) ≈ comoving_volume.(c, z_grid) rtol = 1.0e-12
        @test comoving_radial_distance(sol) ≈
            comoving_radial_distance.(c, z_grid) rtol = 1.0e-12
        @test luminosity_distance(sol) ≈ luminosity_distance.(c, z_grid) rtol = 1.0e-12
        @test comoving_volume_element(sol) ≈
            comoving_volume_element.(c, z_grid) rtol = 1.0e-12
    end

    # The grid need not start at zero: 0 is prepended internally. A shifted grid agrees to
    # rounding error, at the shared nodes, with the zero-prepended grid: the leading
    # zero-width interval contributes exactly 0 and every following interval is the same
    # affine map. Prefix scans may reassociate additions, so they need not be bit-identical.
    c = FlatLCDM(67.0, 0.315)
    z_shift = collect(LinRange(0.5, 20.0, 128))
    shifted = solve(c; grid = z_shift)
    prepended = solve(c; grid = [0.0; z_shift])
    for f in (comoving_radial_distance, luminosity_distance, comoving_volume_element)
        @test f(shifted) ≈ f(prepended)[2:end] rtol = 1.0e-12
    end
    # A shifted grid at production density is also accurate, except for its first
    # interval [0, 0.5], which is ~25x wider than the rest and dominates the
    # composite-rule error (~1e-9 there). (The 128-point grid above is deliberately
    # coarse — validity is not accuracy, and the grid policy is caller-owned.)
    z_fine = collect(LinRange(0.5, 20.0, 1024))
    @test comoving_radial_distance(solve(c; grid = z_fine)) ≈
        comoving_radial_distance.(c, z_fine) rtol = 1.0e-8

    builders = (
        (v -> FlatLCDM(67.0, v), 0.315),
        (v -> FlatLCDM(v, 0.315), 67.0),
        (v -> FlatWCDM(67.0, 0.315, v), -0.9),
        (v -> FlatW0WaCDM(67.0, 0.315, -0.9, v), 0.2),
        (v -> LCDM(67.0, 0.315, v), 0.1),
        (v -> WCDM(67.0, 0.315, v, -0.9), -0.1),
        (v -> W0WaCDM(67.0, v, -0.1, -0.9, 0.2), 0.315),
    )

    # ForwardDiff propagates through the full grid calculation.
    for (build, x0) in builders
        f_grid = v -> sum(luminosity_distance(solve(build(v); grid = z_grid)))
        d = ForwardDiff.derivative(f_grid, x0)
        @test isfinite(d)
        @test d != 0.0
        h = sqrt(eps(x0))
        @test d ≈ (f_grid(x0 + h) - f_grid(x0 - h)) / (2h) rtol = 1.0e-5
    end

    # And through the scalar path.
    for (build, x0) in builders
        f_scalar = v -> luminosity_distance(build(v), 1.5)
        d = ForwardDiff.derivative(f_scalar, x0)
        @test isfinite(d)
        @test d != 0.0
        h = sqrt(eps(x0))
        @test d ≈ (f_scalar(x0 + h) - f_scalar(x0 - h)) / (2h) rtol = 1.0e-5
    end
end

@testset "redshift derivatives at zero" begin
    for c in ALL_MODELS
        @test ForwardDiff.derivative(z -> comoving_radial_distance(c, z), 0.0) ≈
            hubble_distance(c)
        @test ForwardDiff.derivative(z -> luminosity_distance(c, z), 0.0) ≈
            hubble_distance(c)
    end
end
