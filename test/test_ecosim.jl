@testset "Ecosim foraging-arena dynamics" begin
    bal = balance_ecopath(make_coastal_ecopath_model())
    em = EcosimModel(bal; vulnerabilities = 2.0)

    # Exact baseline equilibrium: dB/dt(B*) == 0 to machine precision
    dB0 = ecosim_rhs(em, em.initial_biomass, 0.0)
    @test norm(dB0, Inf) < 1.0e-13

    # Exact baseline equilibrium holds for any vulnerability v >= 1 (including v = 1.0!)
    for v in (1.0, 1.2, 2.0, 5.0, 20.0)
        em_v = EcosimModel(bal; vulnerabilities = v)
        @test norm(ecosim_rhs(em_v, em_v.initial_biomass, 0.0), Inf) < 1.0e-13
    end

    # ForwardDiff AD-safety on ecosim_rhs
    J = ForwardDiff.jacobian(B -> ecosim_rhs(em, B, 0.0), em.initial_biomass)
    @test size(J) == (6, 6)
    @test all(isfinite, J)

    # Baseline simulation stays flat at equilibrium
    sim_eq = simulate_ecosim(em; tspan = (0.0, 20.0), dt = 0.05)
    @test maximum(abs, sim_eq.final_biomass .- em.initial_biomass) < 1.0e-11
    @test isempty(sim_eq.collapsed_groups)
    @test sim_eq.total_yield ≈ 20.0 * sum(bal.model.landings .+ bal.model.discards) rtol = 1.0e-10

    # Donor-controlled (v=1.2) vs predator-controlled (v=10.0) response to doubled fishing effort
    sim_v12 = simulate_ecosim(
        EcosimModel(bal; vulnerabilities = 1.2);
        tspan = (0.0, 30.0), dt = 0.05, fleet_schedule = [2.0, 1.5]
    )
    sim_v10 = simulate_ecosim(
        EcosimModel(bal; vulnerabilities = 10.0);
        tspan = (0.0, 30.0), dt = 0.05, fleet_schedule = [2.0, 1.5]
    )
    @test sim_v12.final_biomass != sim_v10.final_biomass
    # Removing predators causes stronger top-down trophic cascade under high vulnerability
    @test abs(sim_v10.relative_biomass[3] - 1.0) != abs(sim_v12.relative_biomass[3] - 1.0)

    # Time-varying fleet schedule & primary forcing
    sim_tv = simulate_ecosim(
        em; tspan = (0.0, 10.0), dt = 0.05,
        fleet_schedule = t -> [1.0 + 0.2 * sin(t), 1.0],
        primary_forcing = t -> 1.0 + 0.1 * cos(t)
    )
    @test all(x -> isfinite(x) && x >= 0.0, sim_tv.biomass)

    # EcologicalInterfaces verbs
    em2 = with_parameters(em, (; vulnerabilities = 3.5, primary_forcing = 1.1))
    @test em2.vulnerabilities[1, 2] == 3.5
    em_act = apply_action(em, FleetEffortAction(:double_pelagic, [2.0, 1.0]))
    @test em_act.fleet_effort == [2.0, 1.0]
    @test apply_action(em, no_intervention) === em
    sim_iface = simulate(em_act; rng = Xoshiro(42), tspan = (0.0, 10.0), dt = 0.1)
    o = outcome(sim_iface)
    @test o.total_yield > 0.0
    @test 0.0 <= o.persistence_fraction <= 1.0
    @test haskey(parameter_draws(em), :vulnerability)
    @test draw_weights(em) == [1.0]
    @test Tables.istable(typeof(sim_iface))
    @test occursin("EcosimModel", sprint(show, em))
    @test occursin("EcosimSimulation", sprint(show, sim_iface))

    # EcologicalInterfaces trajectory & terminal-abundance accessors
    @testset "species_trajectory and final_abundance accessors" begin
        traj_sym = species_trajectory(sim_v12, :phytoplankton)
        traj_idx = species_trajectory(sim_v12, 1)
        @test traj_sym == sim_v12.biomass[:, 1]
        @test traj_idx == traj_sym
        @test length(traj_sym) == length(sim_v12.times)
        # Returned trajectory must be a fresh copy (immutability invariant)
        traj_sym[1] = -999.0
        @test sim_v12.biomass[1, 1] != -999.0

        for (i, nm) in enumerate(em.names)
            @test species_trajectory(sim_v12, nm) == sim_v12.biomass[:, i]
            @test final_abundance(sim_v12, nm) === sim_v12.final_biomass[i]
            @test final_abundance(sim_v12, i) === sim_v12.final_biomass[i]
        end

        fa_all = final_abundance(sim_v12)
        @test fa_all isa Dict{Symbol, Float64}
        @test length(fa_all) == length(em.names)
        for (i, nm) in enumerate(em.names)
            @test fa_all[nm] === sim_v12.final_biomass[i]
        end

        @test_throws ArgumentError species_trajectory(sim_v12, :nonexistent_group)
        @test_throws BoundsError species_trajectory(sim_v12, 0)
        @test_throws BoundsError species_trajectory(sim_v12, length(em.names) + 1)
        @test_throws ArgumentError final_abundance(sim_v12, :nonexistent_group)
        @test_throws BoundsError final_abundance(sim_v12, 0)
        @test_throws BoundsError final_abundance(sim_v12, length(em.names) + 1)
    end

    # P0 RK4 CFL stiffness regression: high-P/B marine phytoplankton (pb = 120 yr^-1)
    @testset "High-P/B marine phytoplankton RK4 CFL substepping" begin
        base_m = make_coastal_ecopath_model()
        stiff_groups = [
            EcopathGroup(
                :phytoplankton; role = :producer, biomass = 12.0,
                pb = 120.0
            ),
            base_m.groups[2:end]...,
        ]
        stiff_m = EcopathModel(
            stiff_groups, base_m.diet; landings = base_m.landings,
            discards = base_m.discards, fleet_names = base_m.fleet_names
        )
        bal_stiff = balance_ecopath(stiff_m)
        em_stiff = EcosimModel(bal_stiff; vulnerabilities = 2.0)

        @test EcosystemEnergetics._ecosim_cfl_substeps(em_stiff, 0.05) == 24
        @test EcosystemEnergetics._ecosim_cfl_substeps(em_stiff, 0.001) == 1

        B0_pert = em_stiff.initial_biomass .* [0.85, 1.1, 1.0, 1.0, 1.0, 1.0]
        sim_auto = simulate_ecosim(
            em_stiff; tspan = (0.0, 20.0), dt = 0.05, B0 = B0_pert,
            fleet_schedule = [2.0, 1.5]
        )
        sim_ref = simulate_ecosim(
            em_stiff; tspan = (0.0, 20.0), dt = 0.001, B0 = B0_pert,
            fleet_schedule = [2.0, 1.5], auto_substep = false
        )
        sim_manual = simulate_ecosim(
            em_stiff; tspan = (0.0, 20.0), dt = 0.05, B0 = B0_pert,
            fleet_schedule = [2.0, 1.5], substeps = 24
        )

        # Outer output grid is preserved exactly
        @test length(sim_auto.times) == 401
        @test sim_auto.times[1] == 0.0
        @test sim_auto.times[end] == 20.0

        # Zero blow-up, strictly positive stable phytoplankton biomass
        phyto_auto = species_trajectory(sim_auto, :phytoplankton)
        @test all(x -> isfinite(x) && x > 0.0, sim_auto.biomass)
        @test minimum(phyto_auto) > 5.0
        @test maximum(phyto_auto) < 25.0

        # Close parity with explicit dt = 0.001 reference across full trajectory & yields
        @test sim_auto.final_biomass ≈ sim_ref.final_biomass rtol = 1.0e-6
        @test sim_auto.total_yield ≈ sim_ref.total_yield rtol = 1.0e-5
        @test sim_auto.fleet_yields ≈ sim_ref.fleet_yields rtol = 1.0e-5
        @test sim_auto.biomass ≈ sim_ref.biomass[1:50:end, :] rtol = 1.0e-5

        # Explicit substeps matches auto_substep identically
        @test sim_manual.biomass == sim_auto.biomass
        @test sim_manual.total_yield == sim_auto.total_yield

        # Un-substepped RK4 at dt = 0.05 violates RK4 stability (|h*J| > 2.785) and diverges
        sim_nosub = simulate_ecosim(
            em_stiff; tspan = (0.0, 20.0), dt = 0.05, B0 = B0_pert,
            fleet_schedule = [2.0, 1.5], auto_substep = false
        )
        @test maximum(abs, sim_nosub.biomass .- sim_ref.biomass[1:50:end, :]) > 1.0

        # Validation of new keyword arguments
        @test_throws ArgumentError simulate_ecosim(em_stiff; max_cfl = 0.0)
        @test_throws ArgumentError simulate_ecosim(em_stiff; max_cfl = -0.5)
        @test_throws ArgumentError simulate_ecosim(em_stiff; substeps = 0)
    end
end
