# Background solutions provide H₀(sol) and scalar/vector methods for E,
# comoving_radial_distance, comoving_transverse_distance and age. Keep the
# derived observables independent of the solver's time coordinate and storage.
hubble_parameter(sol, z) = H₀(sol) .* E(sol, z)
hubble_distance(sol, z) = hubble_distance(sol) ./ E(sol, z)
angular_diameter_distance(sol, z) = comoving_transverse_distance(sol, z) ./ (1 .+ z)
luminosity_distance(sol, z) = (1 .+ z) .* comoving_transverse_distance(sol, z)
distmod(sol, z) = 5 .* log10.(luminosity_distance(sol, z)) .+ 25
lookback_time(sol, z) = age(sol, 0) .- age(sol, z)

function comoving_volume_element(sol, z)
    return hubble_distance(sol, z) .* comoving_transverse_distance(sol, z) .^ 2
end

function distance_and_volume_grid(sol, z)
    return _distance_and_volume_grid(
        z, hubble_distance(sol), comoving_radial_distance(sol, z),
        inv.(E(sol, z)), comoving_transverse_distance(sol, z)
    )
end
