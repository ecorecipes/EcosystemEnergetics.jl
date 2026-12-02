@testset "NPZD mass conservation and Loladze (2000) stoichiometry" begin
    # Closed NPZD exact mass conservation
    npzd = NPZDModel(; m_z_quad = 0.05)
    S = npzd_stoichiometry_matrix(npzd)
    @test size(S) == (4, 6)
    @test maximum(abs, ones(1, 4) * S) < 1.0e-15

    sim_npzd = simulate_npzd(npzd; tspan = (0.0, 200.0), dt = 0.05)
    @test sim_npzd.max_mass_drift < 1.0e-12
    @test sim_npzd.total_mass[end] ≈ sum(npzd.initial_state) atol = 1.0e-12

    # Open NPZD with external input > 0 and sinking loss > 0 changes mass
    npzd_open = with_parameters(npzd, (; external_input = 0.05, sinking_loss = 0.05))
    sim_open = simulate_npzd(npzd_open; tspan = (0.0, 100.0), dt = 0.05)
    @test all(x -> isfinite(x) && x >= 0.0, sim_open.N)
    @test sim_open.max_mass_drift > 1.0e-3

    # EcologicalInterfaces & Tables on NPZD
    act_npzd = apply_action(
        npzd_open,
        EnergeticsParameterAction(:abate, (; external_input = 0.0))
    )
    @test act_npzd.external_input == 0.0
    o_npzd = outcome(simulate(npzd; rng = Xoshiro(1), tspan = (0.0, 50.0), dt = 0.1))
    @test o_npzd.max_mass_drift < 1.0e-12
    @test Tables.istable(typeof(sim_npzd))
    @test haskey(parameter_draws(npzd), :v_max)
    @test draw_weights(npzd) == [1.0]

    # Loladze, Kuang & Elser (2000) stoichiometric regimes across light gradient K
    # 1. Low light (K = 0.4): carbon-limited stable equilibrium
    m_low = LoladzeModel(; K = 0.4)
    eq_low = loladze_equilibrium(m_low)
    @test eq_low.regime === :carbon_limited
    @test norm(loladze_rhs(m_low, eq_low.state), Inf) < 1.0e-12
    sim_low = simulate_loladze(m_low; tspan = (0.0, 300.0), dt = 0.05)
    @test sim_low.grazer_persisted
    @test sim_low.producer[end] ≈ eq_low.state[1] atol = 1.0e-4
    @test sim_low.grazer[end] ≈ eq_low.state[2] atol = 1.0e-4

    # 2. Intermediate light (K = 0.6): Hopf limit cycle
    m_hopf = LoladzeModel(; K = 0.6)
    sim_hopf = simulate_loladze(m_hopf; tspan = (0.0, 400.0), dt = 0.05)
    o_hopf = outcome(sim_hopf)
    @test o_hopf.grazer_persisted == 1.0
    @test o_hopf.amplitude_producer > 0.15
    @test o_hopf.amplitude_grazer > 0.15

    # 3. Higher light (K = 1.25): P-limited restabilised equilibrium with lower grazer biomass
    m_plim = LoladzeModel(; K = 1.25)
    eq_plim = loladze_equilibrium(m_plim)
    @test eq_plim.regime === :phosphorus_limited
    @test eq_plim.quota < m_plim.theta
    @test norm(loladze_rhs(m_plim, eq_plim.state), Inf) < 1.0e-11
    sim_plim = simulate_loladze(m_plim; tspan = (0.0, 300.0), dt = 0.05)
    @test sim_plim.producer[end] ≈ eq_plim.state[1] atol = 1.0e-4
    @test sim_plim.grazer[end] ≈ eq_plim.state[2] atol = 1.0e-4

    # 4. High light (K = 2.0): paradox of energy enrichment -> grazer extinction!
    m_ext = LoladzeModel(; K = 2.0)
    eq_ext = loladze_equilibrium(m_ext)
    @test eq_ext.regime === :grazer_extinct
    @test eq_ext.state ≈ [2.0, 0.0] atol = 1.0e-12
    sim_ext = simulate_loladze(m_ext; tspan = (0.0, 500.0), dt = 0.05)
    @test !sim_ext.grazer_persisted
    @test sim_ext.grazer[end] < 1.0e-4
    @test sim_ext.producer[end] > 1.99

    # StoichiometryError guards
    @test_throws StoichiometryError LoladzeModel(; q = 0.05, theta = 0.03)
    @test_throws StoichiometryError LoladzeModel(;
        P_total = 0.01, theta = 0.03,
        initial_state = [0.2, 0.5]
    )
    @test_throws StoichiometryError NPZDModel(; assimilation = 1.2)
    @test Tables.istable(typeof(sim_low))
    @test haskey(parameter_draws(m_low), :K)
    @test draw_weights(m_low) == [1.0]
end
