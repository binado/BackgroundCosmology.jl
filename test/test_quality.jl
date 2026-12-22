using Aqua
using JET

@testset "Aqua" begin
    Aqua.test_all(Hubble)
end

# JET loads empty stubs on unsupported Julia versions; skip its checks there.
if JET.JET_AVAILABLE
    @testset "JET" begin
        JET.test_package(Hubble; target_modules = (Hubble,))
    end
end
