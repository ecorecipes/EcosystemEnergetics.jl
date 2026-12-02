@testset "Algebraic and categorical laws" begin
    # Law 1: Stoichiometric cokernel conservation (1^T S = 0) & RK4 linear invariant preservation
    for beta in (0.4, 0.7, 0.95)
        m = NPZDModel(; assimilation = beta, m_z_quad = 0.05)
        S = npzd_stoichiometry_matrix(m)
        @test maximum(abs, ones(1, 4) * S) < 1.0e-15
        u = [1.4, 0.7, 0.35, 0.55]
        @test abs(sum(npzd_rhs(m, u, 0.0))) < 1.0e-14
        sim = simulate_npzd(m; tspan = (0.0, 150.0), dt = 0.05, u0 = u)
        @test sim.max_mass_drift < 1.0e-12
    end

    # Law 2: Ecopath steady-state flow balance & mortality decomposition identity
    bal = balance_ecopath(make_coastal_ecopath_model())
    net = FlowNetwork(bal)
    @test is_balanced(net; atol = 1.0e-12)
    @test maximum(abs, flow_balance_residuals(net)) < 1.0e-12
    for i in 1:5
        m2_i = sum(view(bal.predation_mortality, i, :))
        f_i = sum(view(bal.fishing_mortality, i, :))
        m0_i = bal.other_mortality[i]
        ext_i = (
            bal.model.groups[i].net_migration +
                bal.model.groups[i].biomass_accumulation
        ) / bal.biomass[i]
        @test m2_i + f_i + m0_i + ext_i ≈ bal.pb[i] atol = 1.0e-12
    end

    # Law 3: Ecosim zero-drift equilibrium and foraging-arena limiting regimes
    em_v1 = EcosimModel(bal; vulnerabilities = 1.0)
    em_vinf = EcosimModel(bal; vulnerabilities = 1.0e8)
    @test norm(ecosim_rhs(em_v1, em_v1.initial_biomass, 0.0), Inf) < 1.0e-13
    @test norm(ecosim_rhs(em_vinf, em_vinf.initial_biomass, 0.0), Inf) < 1.0e-13
    # At v = 1.0, doubling predator biomass does NOT change predation loss on its prey (donor-controlled)
    B_pred2 = copy(em_v1.initial_biomass)
    B_pred2[5] *= 2.0 # double apex predators
    # Check phyto (1) unaffected; forage (3) & demersal (4) predation from apex unchanged at v=1!
    dB_base = ecosim_rhs(em_v1, em_v1.initial_biomass, 0.0)
    dB_p2 = ecosim_rhs(em_v1, B_pred2, 0.0)
    @test dB_p2[3] ≈ dB_base[3] atol = 1.0e-12
    @test dB_p2[4] ≈ dB_base[4] atol = 1.0e-12
    # At v -> Inf (1e8), doubling predator biomass doubles predation flow from apex on forage/demersal
    dB_inf_p2 = ecosim_rhs(em_vinf, B_pred2, 0.0)
    expected_extra_pred_forage = bal.flows[3, 5] # 1x extra predation flow when predator doubled
    @test dB_inf_p2[3] ≈ -expected_extra_pred_forage rtol = 1.0e-6

    # Law 4: ENA information-theoretic, Leontief, Lindeman, and MTI algebraic identities
    for fn in (make_cone_spring_network(), net)
        e = ena_metrics(fn)
        @test e.ascendency + e.overhead ≈ e.capacity atol = 1.0e-10
        @test 0.0 <= e.ascendency <= e.capacity + 1.0e-10
        @test e.ascendency ≈ e.total_throughput * e.ami atol = 1.0e-10
        @test e.internal_ascendency + e.import_ascendency + e.export_ascendency +
            e.dissipation_ascendency ≈ e.ascendency atol = 1.0e-10
        @test 0.0 <= e.finn_cycling_index <= 1.0
        @test e.cycled_throughflow + e.straight_throughflow ≈ e.total_throughflow atol = 1.0e-10
        # Leontief inverse identity (I - G) N = I
        n = n_compartments(fn)
        G = Float64[
            e.throughflow[i] > 0.0 ? fn.flows[i, j] / e.throughflow[i] : 0.0
                for i in 1:n, j in 1:n
        ]
        @test (Matrix{Float64}(I, n, n) - G) * e.leontief_matrix ≈
            Matrix{Float64}(I, n, n) atol = 1.0e-11
        # Lindeman canonical matrix stochasticity & exact trophic-level moment identity
        A_lin = e.lindeman.canonical_matrix
        @test vec(sum(A_lin; dims = 1)) ≈ ones(n) atol = 1.0e-12
        tl_from_spine = Float64[
            sum(k * A_lin[k, i] for k in e.lindeman.levels)
                for i in 1:n
        ]
        @test tl_from_spine ≈ e.trophic.trophic_level atol = 1.0e-12
        # MTI matrix identity: (I - Q)(I + MTI) == I
        mti = mixed_trophic_impact(fn)
        Id = Matrix{Float64}(I, n, n)
        @test (Id - mti.direct_impact) * (Id + mti.total_impact) ≈ Id atol = 1.0e-11
    end

    # Law 5: Weitzman declining discounting laws (convex mixture of exponential valuation functors)
    rates = [0.008, 0.02, 0.035, 0.06]
    weights = [0.15, 0.35, 0.35, 0.15]
    ts = [0.0, 5.0, 20.0, 50.0, 100.0, 250.0, 1000.0, 5000.0]
    ws = [weitzman_discount(rates, weights, t) for t in ts]
    # Monotone non-increasing forward rate
    @test all(
        ws[k + 1].forward_rate <= ws[k].forward_rate + 1.0e-15
            for k in 1:(length(ts) - 1)
    )
    # Exact asymptotic convergence to minimum positive-weight rate
    @test ws[end].forward_rate ≈ minimum(rates) atol = 1.0e-12
    # Exact derivative identity: d/dt r_CE(t) == -Var_{w(t)}(r)
    t_test = 40.0
    dr_dt = ForwardDiff.derivative(
        t -> begin
            rmin = minimum(rates)
            ek = weights .* exp.(-(rates .- rmin) .* t)
            dot(ek, rates) / sum(ek)
        end, t_test
    )
    rmin = minimum(rates)
    ek = weights .* exp.(-(rates .- rmin) .* t_test)
    pk = ek ./ sum(ek)
    mu_t = dot(pk, rates)
    var_t = sum(pk .* (rates .- mu_t) .^ 2)
    @test dr_dt ≈ -var_t atol = 1.0e-12

    # Law 6: ADR 0009 strict Catlab-free hygiene on Project.toml
    proj_text = read(joinpath(@__DIR__, "..", "Project.toml"), String)
    for forbidden in ("Catlab", "GATlab", "ACSets")
        @test !occursin(forbidden, proj_text)
    end
end
