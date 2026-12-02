@testset "Weak-dependency extension stubs before loading" begin
    bal = balance_ecopath(make_coastal_ecopath_model())
    sim_model = EcosimModel(bal)
    ts = collect(0.0:1.0:10.0)
    acc = EcosystemServiceAccount(
        [
            EcosystemServiceFlow(
                :fish, :provisioning, ts,
                fill(5.0, length(ts))
            ),
        ]
    )

    err_da1 = try
        ecosim_decision_problem(sim_model, [:bau => 1.0], [:base => (;)]; tspan = (0.0, 5.0))
        nothing
    catch e
        e
    end
    @test err_da1 isa MissingEnergeticsExtensionError
    @test err_da1.operation === :ecosim_decision_problem
    @test err_da1.package === :DecisionAnalysis
    @test occursin("DecisionAnalysis", sprint(showerror, err_da1))

    err_da2 = try
        natural_capital_decision_problem([:bau => acc], [:low => 0.02])
        nothing
    catch e
        e
    end
    @test err_da2 isa MissingEnergeticsExtensionError
    @test err_da2.operation === :natural_capital_decision_problem
    @test err_da2.package === :DecisionAnalysis

    err_am = try
        ecosim_operating_model(sim_model; target_group = :forage_fish)
        nothing
    catch e
        e
    end
    @test err_am isa MissingEnergeticsExtensionError
    @test err_am.operation === :ecosim_operating_model
    @test err_am.package === :AdaptiveManagement
    @test occursin("AdaptiveManagement", sprint(showerror, err_am))

    err_sc = try
        to_ode_problem(NPZDModel())
        nothing
    catch e
        e
    end
    @test err_sc isa MissingEnergeticsExtensionError
    @test err_sc.operation === :to_ode_problem
    @test err_sc.package === :SciMLBase
    @test occursin("SciMLBase", sprint(showerror, err_sc))
end
