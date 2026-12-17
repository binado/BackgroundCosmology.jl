using Aqua
using JET

@testset "Aqua" begin
    Aqua.test_all(BackgroundCosmology)
end

# JET loads empty stubs on unsupported Julia versions; skip its checks there.
if JET.JET_AVAILABLE
    @testset "JET" begin
        JET.test_package(BackgroundCosmology; target_modules = (BackgroundCosmology,))
    end
end
