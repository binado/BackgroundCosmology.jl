using Test
using BackgroundCosmology
using BackgroundCosmology: GaussLegendreRule
import SymBoltz as SB

@testset "SymBoltz background" begin
    M = SB.RMΛ()
    Ωm, Ωr = 0.3, 1.0e-5
    pars = Dict(M.m.Ω₀ => Ωm, M.r.Ω₀ => Ωr, M.g.h => 0.7, M.r.T₀ => 2.7255)
    prob = SB.CosmologyProblem(M, pars; pt = false)
    sol = solve(prob; bgreltol = 1.0e-10, bgabstol = 1.0e-12)
    @test SB.issuccess(sol)
    @test H₀(sol) ≈ 70
    @test hubble_distance(sol) ≈ 299792.458 / 70

    # Independent FLRW quadrature including radiation. Integrate age in √a.
    ΩΛ = 1 - Ωm - Ωr
    expansion(z) = sqrt(Ωr * (1 + z)^4 + Ωm * (1 + z)^3 + ΩΛ)
    rule = GaussLegendreRule(128)
    radial(z) = (299792.458 / 70) * integrate(x -> inv(expansion(x)), 0.0, z, rule)
    time(z) = (3.0856775814913673e19 / 70 / 3.15576e16) *
        integrate(s -> 2s^3 / sqrt(Ωr + Ωm * s^2 + ΩΛ * s^8), 0.0, sqrt(inv(1 + z)), rule)
    z = [1.5, 0.1, 0.75, 0.1]
    d = radial.(z)
    @test E(sol, z) ≈ expansion.(z) rtol = 1.0e-6
    @test comoving_radial_distance(sol, z) ≈ d rtol = 1.0e-6
    @test comoving_transverse_distance(sol, z) ≈ d rtol = 1.0e-6
    @test age(sol, z) ≈ time.(z) rtol = 1.0e-6
    @test lookback_time(sol, z) ≈ time(0.0) .- time.(z) rtol = 1.0e-6
    @test age(sol, 0.0) ≈ time(0.0) rtol = 1.0e-6
    @test comoving_radial_distance(sol, 0.0) ≈ 0 atol = 1.0e-8
    @test comoving_volume(sol, z) ≈ (4π / 3) .* d .^ 3 rtol = 1.0e-6
    @test comoving_volume_element(sol, z) ≈ (299792.458 / 70) .* d .^ 2 ./ expansion.(z) rtol = 1.0e-6

    for f in (
            E, hubble_parameter, hubble_distance, comoving_radial_distance,
            comoving_transverse_distance, luminosity_distance, angular_diameter_distance,
            distmod, comoving_volume, comoving_volume_element, age, lookback_time,
        )
        @test f(sol, first(z)) ≈ first(f(sol, z))
    end
    table = distance_and_volume_grid(sol, z)
    @test table.comoving_distance ≈ d rtol = 1.0e-6
    @test table.luminosity_distance ≈ (1 .+ z) .* d rtol = 1.0e-6
    @test table.differential_comoving_volume ≈ 4π .* comoving_volume_element(sol, z)
end

@testset "Curved geometry" begin
    g = SB.metric()
    M = SB.RMΛ(; g, K = SB.curvature(g))
    Ωk = 0.1
    pars = Dict(M.m.Ω₀ => 0.3, M.r.Ω₀ => 1.0e-5, M.g.h => 0.7, M.r.T₀ => 2.7255, M.K.Ω₀ => Ωk)
    prob = SB.CosmologyProblem(M, pars; pt = false)
    sol = solve(prob)
    z = [0.5, 1.0]
    d_h = hubble_distance(sol)
    table = distance_and_volume_grid(sol, z)
    x = sqrt(Ωk) .* table.comoving_distance ./ d_h
    d_m = d_h .* sinh.(x) ./ sqrt(Ωk)
    @test comoving_transverse_distance(sol, z) ≈ d_m
    @test table.luminosity_distance ≈ (1 .+ z) .* d_m
    @test table.differential_comoving_volume ≈ 4π .* d_m .^ 2 .* hubble_distance(sol, z)
    @test comoving_volume(sol, z) ≈ π * (d_h / sqrt(Ωk))^3 .* (sinh.(2 .* x) .- 2 .* x)
end
