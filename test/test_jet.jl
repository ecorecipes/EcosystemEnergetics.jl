using JET
using EcosystemEnergetics
using Test

@testset "JET static analysis" begin
    JET.test_package(EcosystemEnergetics; target_modules = (EcosystemEnergetics,), toplevel_logger = nothing)
end
