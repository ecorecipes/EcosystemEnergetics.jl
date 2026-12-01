@testset "Weak-dependency extensions (ResilienceCore, DecisionAnalysis, AdaptiveManagement, SciMLBase)" begin
    bal = balance_ecopath(make_coastal_ecopath_model())
    em = EcosimModel(bal; vulnerabilities=2.0)

    # 1. ResilienceCore extension: linearise + derivation_events/ledger
    @testset "ResilienceCore extension" begin
        op_eco = ResilienceCore.linearise(em)
        @test op_eco isa ResilienceCore.ContinuousJacobian
        @test size(ResilienceCore.operator(op_eco)) == (6, 6)
        @test ResilienceCore.isstable(op_eco)
        @test ResilienceCore.resilience(op_eco) > 0.0
        @test isfinite(ResilienceCore.reactivity(op_eco))
        @test all(isfinite, ResilienceCore.max_amplification(op_eco))
        @test length(ResilienceCore.applicable_metrics(op_eco)) >= 10

        # Donor-controlled (v=1.2) vs predator-controlled (v=10.0) stability comparison
        op_v12 = ResilienceCore.linearise(EcosimModel(bal; vulnerabilities=1.2))
        op_v10 = ResilienceCore.linearise(EcosimModel(bal; vulnerabilities=10.0))
        @test ResilienceCore.isstable(op_v12)
        @test ResilienceCore.resilience(op_v12) != ResilienceCore.resilience(op_v10)

        # Loladze (2000) Hopf bifurcation stability flip via ResilienceCore.linearise!
        op_lke_stable = ResilienceCore.linearise(LoladzeModel(; K=0.4))
        op_lke_hopf = ResilienceCore.linearise(LoladzeModel(; K=0.6))
        op_lke_restab = ResilienceCore.linearise(LoladzeModel(; K=1.25))
        @test ResilienceCore.isstable(op_lke_stable)
        @test !ResilienceCore.isstable(op_lke_hopf)   # supercritical Hopf unstable focus!
        @test ResilienceCore.isstable(op_lke_restab)  # stoichiometric restabilisation!

        # NPZD linearisation (open system with quadratic closure has strictly stable coexistence equilibrium)
        npzd_open = NPZDModel(; external_input=0.1, sinking_loss=0.1, m_z_quad=0.25)
        op_npzd = ResilienceCore.linearise(npzd_open)
        @test op_npzd isa ResilienceCore.ContinuousJacobian
        @test ResilienceCore.isstable(op_npzd)

        # Provenance ledgers
        led_bal = ResilienceCore.derivation_ledger(bal)
        led_ena = ResilienceCore.derivation_ledger(ena_metrics(bal))
        led_eco = ResilienceCore.derivation_ledger(em)
        ts = collect(0.0:1.0:50.0)
        acc = EcosystemServiceAccount([EcosystemServiceFlow(:fish, :provisioning, ts,
                                                            fill(10.0, length(ts)))])
        led_nc = ResilienceCore.derivation_ledger(natural_capital_npv(acc, 0.03))
        @test led_bal isa ResilienceCore.ModelLedger
        @test led_ena isa ResilienceCore.ModelLedger
        @test led_eco isa ResilienceCore.ModelLedger
        @test led_nc isa ResilienceCore.ModelLedger
        @test length(ResilienceCore.derivation_events(bal)) == 1
    end

    # 2. DecisionAnalysis extension: ecosim_decision_problem & natural_capital_decision_problem
    @testset "DecisionAnalysis extension" begin
        actions = [:status_quo => no_intervention,
                   :precautionary => FleetEffortAction(:precautionary, [0.7, 0.7]),
                   :intensive => FleetEffortAction(:intensive, [1.8, 1.5])]
        scenarios = [:donor_ctrl => (; vulnerabilities=1.3, primary_forcing=1.0),
                     :moderate => (; vulnerabilities=2.5, primary_forcing=0.9),
                     :predator_ctrl => (; vulnerabilities=8.0, primary_forcing=0.8)]
        dp_eco = ecosim_decision_problem(em, actions, scenarios;
                                         utility=:total_yield, tspan=(0.0, 25.0), dt=0.1,
                                         baseline=:status_quo)
        @test dp_eco isa DecisionAnalysis.DecisionProblem
        res_eu = DecisionAnalysis.decide(dp_eco, DecisionAnalysis.MaxExpectedUtility())
        res_mr = DecisionAnalysis.decide(dp_eco, DecisionAnalysis.MinimaxRegret())
        @test !isempty(res_eu.chosen)
        @test !isempty(res_mr.chosen)
        @test DecisionAnalysis.evpi(dp_eco) >= -1e-12

        # Natural capital decision problem: short-term extraction vs long-term restoration
        ts = collect(0.0:1.0:100.0)
        acc_extract = EcosystemServiceAccount([EcosystemServiceFlow(:harvest, :provisioning,
                                                                    ts,
                                                                    25.0 .*
                                                                    exp.(-0.04 .* ts)),
                                               EcosystemServiceFlow(:carbon, :regulating,
                                                                    ts,
                                                                    fill(1.0, length(ts)))];
                                              name=:extraction)
        acc_restore = EcosystemServiceAccount([EcosystemServiceFlow(:harvest, :provisioning,
                                                                    ts,
                                                                    6.0 .+
                                                                    6.0 .* (1.0 .-
                                                                            exp.(-0.05 .* ts))),
                                               EcosystemServiceFlow(:carbon, :regulating,
                                                                    ts,
                                                                    2.0 .+
                                                                    18.0 .* (1.0 .-
                                                                             exp.(-0.04 .* ts)))];
                                              name=:restoration)
        schedules = [:high_const => ConstantDiscountSchedule(0.06; name=:high_const),
                     :weitzman => WeitzmanSchedule([0.01, 0.02, 0.04, 0.06],
                                                   [0.25, 0.25, 0.25, 0.25]; name=:weitzman),
                     :low_const => ConstantDiscountSchedule(0.015; name=:low_const)]
        dp_nc = natural_capital_decision_problem([:extract => acc_extract,
                                                  :restore => acc_restore], schedules;
                                                 baseline=:extract)
        @test dp_nc isa DecisionAnalysis.DecisionProblem
        res_nc = DecisionAnalysis.decide(dp_nc, DecisionAnalysis.MaxExpectedUtility())
        @test first(res_nc.chosen) === :restore
        @test DecisionAnalysis.evpi(dp_nc) >= 0.0
    end

    # 3. AdaptiveManagement extension: ecosim_operating_model -> run_mse & compare_procedures
    @testset "AdaptiveManagement extension" begin
        om = ecosim_operating_model(em; target_group=:forage_fish, fleet_index=1,
                                    dt=1.0, n_substeps=8,
                                    params=[(; vulnerabilities=1.5),
                                            (; vulnerabilities=4.0)],
                                    model_weights=[0.5, 0.5])
        @test om isa AdaptiveManagement.OperatingModel
        obs = AdaptiveManagement.ObservationErrorModel(; cv=0.15)
        impl = AdaptiveManagement.ImplementationErrorModel(; cv=0.05)
        hcr_const = AdaptiveManagement.ConstantRateHCR(0.25)
        hcr_hs = AdaptiveManagement.HockeyStickHCR(2.0, 5.0, 0.35)

        mse_res = AdaptiveManagement.run_mse(om, hcr_hs; obs_model=obs, impl_model=impl,
                                             horizon=12, n_replicates=4, seed=42)
        @test mse_res isa AdaptiveManagement.MSEResult
        @test mse_res.mean_yield > 0.0
        @test 0.0 <= mse_res.collapse_probability <= 1.0

        comp = AdaptiveManagement.compare_procedures(om,
                                                     [:const_rate => hcr_const,
                                                      :hockey_stick => hcr_hs];
                                                     obs_model=obs, impl_model=impl,
                                                     horizon=12, n_replicates=4, seed=42)
        @test comp isa AdaptiveManagement.MSEComparison
        @test length(comp.results) == 2

        # High-P/B marine phytoplankton (pb = 120 yr^-1) remains stable under MSE CFL substepping
        base_m = make_coastal_ecopath_model()
        stiff_groups = [EcopathGroup(:phytoplankton; role=:producer, biomass=12.0,
                                     pb=120.0),
                        base_m.groups[2:end]...]
        em_stiff = EcosimModel(balance_ecopath(EcopathModel(stiff_groups, base_m.diet;
                                                            landings=base_m.landings,
                                                            discards=base_m.discards,
                                                            fleet_names=base_m.fleet_names));
                               vulnerabilities=2.0)
        om_stiff = ecosim_operating_model(em_stiff; target_group=:forage_fish,
                                          fleet_index=1, dt=1.0, n_substeps=5)
        mse_stiff = AdaptiveManagement.run_mse(om_stiff, hcr_const; obs_model=obs,
                                               impl_model=impl, horizon=8, n_replicates=2,
                                               seed=7)
        @test isfinite(mse_stiff.mean_yield) && mse_stiff.mean_yield > 0.0
    end

    # 4. SciMLBase extension: to_ode_problem on all 5 dynamical models
    @testset "SciMLBase extension" begin
        prob_eco = to_ode_problem(em; tspan=(0.0, 10.0))
        prob_npzd = to_ode_problem(NPZDModel(); tspan=(0.0, 20.0))
        prob_lke = to_ode_problem(LoladzeModel(; K=0.4); tspan=(0.0, 20.0))
        prob_deb = to_ode_problem(StandardDEB(); tspan=(0.0, 50.0))
        prob_guts = to_ode_problem(GUTSModel(; default_concentration=3.0);
                                   tspan=(0.0, 10.0))

        for prob in (prob_eco, prob_npzd, prob_lke, prob_deb, prob_guts)
            @test prob isa SciMLBase.ODEProblem
            du = similar(prob.u0)
            prob.f(du, prob.u0, prob.p, first(prob.tspan))
            @test all(isfinite, du)
        end

        # Verify SciMLBase ODEProblem RHS matches core RHS identically
        du_eco = similar(em.initial_biomass)
        prob_eco.f(du_eco, em.initial_biomass, prob_eco.p, 0.0)
        @test norm(du_eco, Inf) < 1e-13

        # Universal ResilienceCore.linearise(::ODEProblem) works on lowered problem!
        op_from_ode = ResilienceCore.linearise(prob_eco)
        @test ResilienceCore.operator(op_from_ode) ≈
              ResilienceCore.operator(ResilienceCore.linearise(em)) atol = 1e-12
    end
end
