using Test
using Hubble

@testset "Hubble" begin
    include("test_cosmology.jl")
    include("test_time.jl")
    include("test_quadrature.jl") # before anything loads Integrals
    include("test_method.jl")
    include("test_interpolant.jl") # before anything loads DataInterpolations
    include("test_solution.jl")
    include("test_units.jl") # before Aqua, needs only DynamicQuantities
    include("test_quality.jl")
end
