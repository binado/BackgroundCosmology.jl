using Test
using BackgroundCosmology

@testset "BackgroundCosmology" begin
    include("test_cosmology.jl")
    include("test_time.jl")
    include("test_method.jl")
    include("test_interpolant.jl") # before anything loads DataInterpolations
    include("test_solution.jl")
    include("test_units.jl") # before Aqua, so the extension is checked too
    include("test_quality.jl")
end
