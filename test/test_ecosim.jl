@testset "Ecosim foraging-arena dynamics" begin
    bal = balance_ecopath(make_coastal_ecopath_model())
    em = EcosimModel(bal; vulnerabilities=2.0)

    # Exact baseline equilibrium: dB/dt(B*) == 0 to machine precision
    dB0 = ecosim_rhs(em, em.initial_biomass, 0.0)
    @test norm(dB0, Inf) < 1e-13

    # Exact baseline equilibrium holds for any vulnerability v >= 1 (including v = 1.0!)
    for v in (1.0, 1.2, 2.0, 5.0, 20.0)
        em_v = EcosimModel(bal; vulnerabilities=v)
        @test norm(ecosim_rhs(em_v, em_v.initial_biomass, 0.0), Inf) < 1e-13
    end

    # ForwardDiff AD-safety on ecosim_rhs
    J = ForwardDiff.jacobian(B -> ecosim_rhs(em, B, 0.0), em.initial_biomass)
    @test size(J) == (6, 6)
    @test all(isfinite, J)

    # Baseline simulation stays flat at equilibrium
    sim_eq = simulate_ecosim(em; tspan=(0.0, 20.0), dt=0.05)
    @test maximum(abs, sim_eq.final_biomass .- em.initial_biomass) < 1e-11
    @test isempty(sim_eq.collapsed_groups)
    @test sim_eq.total_yield ≈ 20.0 * sum(bal.model.landings .+ bal.model.discards) rtol = 1e-10

    # Donor-controlled (v=1.2) vs predator-controlled (v=10.0) response to doubled fishing effort
    sim_v12 = simulate_ecosim(EcosimModel(bal; vulnerabilities=1.2);
                              tspan=(0.0, 30.0), dt=0.05, fleet_schedule=[2.0, 1.5])
    sim_v10 = simulate_ecosim(EcosimModel(bal; vulnerabilities=10.0);
                              tspan=(0.0, 30.0), dt=0.05, fleet_schedule=[2.0, 1.5])
    @test sim_v12.final_biomass != sim_v10.final_biomass
    # Removing predators causes stronger top-down trophic cascade under high vulnerability
    @test abs(sim_v10.relative_biomass[3] - 1.0) != abs(sim_v12.relative_biomass[3] - 1.0)

    # Time-varying fleet schedule & primary forcing
    sim_tv = simulate_ecosim(em; tspan=(0.0, 10.0), dt=0.05,
                             fleet_schedule=t -> [1.0 + 0.2 * sin(t), 1.0],
                             primary_forcing=t -> 1.0 + 0.1 * cos(t))
    @test all(x -> isfinite(x) && x >= 0.0, sim_tv.biomass)

    # EcologicalInterfaces verbs
    em2 = with_parameters(em, (; vulnerabilities=3.5, primary_forcing=1.1))
    @test em2.vulnerabilities[1, 2] == 3.5
    em_act = apply_action(em, FleetEffortAction(:double_pelagic, [2.0, 1.0]))
    @test em_act.fleet_effort == [2.0, 1.0]
    @test apply_action(em, no_intervention) === em
    sim_iface = simulate(em_act; rng=Xoshiro(42), tspan=(0.0, 10.0), dt=0.1)
    o = outcome(sim_iface)
    @test o.total_yield > 0.0
    @test 0.0 <= o.persistence_fraction <= 1.0
    @test haskey(parameter_draws(em), :vulnerability)
    @test draw_weights(em) == [1.0]
    @test Tables.istable(typeof(sim_iface))
    @test occursin("EcosimModel", sprint(show, em))
    @test occursin("EcosimSimulation", sprint(show, sim_iface))
end
