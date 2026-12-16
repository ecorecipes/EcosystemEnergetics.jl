using Test
using EcosystemEnergetics
using ForwardDiff
using LinearAlgebra
using Random
using Statistics
using Tables

include("helpers.jl")

@testset "EcosystemEnergetics" begin
    # Must run BEFORE loading weak-dependency packages so MissingEnergeticsExtensionError
    # stubs are genuinely exercised.
    include("test_extension_stubs.jl")

    using AdaptiveManagement: AdaptiveManagement
    using DecisionAnalysis: DecisionAnalysis
    using HiGHS: HiGHS
    using JSON: JSON
    using ResilienceCore: ResilienceCore
    using SciMLBase: SciMLBase

    include("test_ecopath.jl")
    include("test_ena.jl")
    include("test_p2_gaps.jl")
    include("test_ecosim.jl")
    include("test_stoichiometry.jl")
    include("test_deb_tktd.jl")
    include("test_natural_capital.jl")
    include("test_peatland.jl")
    include("test_extensions.jl")
    include("test_algebraic_laws.jl")
    include("test_validation.jl")
    include("test_docstrings.jl")
    include("test_aqua.jl")
    include("test_jet.jl")
end
