@testset "Priority 2 Gaps: flow_network_from_ode & window_of_vitality" begin
    @testset "check_thermodynamic_efficiency" begin
        ok = check_thermodynamic_efficiency([0.4, 0.85, 1.0]; names = [:R, :x1, :x2])
        @test ok.valid
        @test isempty(ok.violations)
        @test ok.max_efficiency ≈ 1.0
        @test occursin("ThermodynamicAudit", sprint(show, ok))

        # Paper 24 raw parameter units violate e_i = g_i / c_i <= 1 (g1/c1 ≈ 4.57, g2/c2 ≈ 4.29)
        bad_p24 = check_thermodynamic_efficiency([1.6, 1.5], [0.35, 0.35]; names = [:x1, :x2])
        @test !bad_p24.valid
        @test bad_p24.violations == [:x1, :x2]
        @test bad_p24.efficiencies[1] ≈ 1.6 / 0.35
        @test bad_p24.max_efficiency ≈ 1.6 / 0.35

        # Zero uptake with zero gain is valid; zero uptake with positive gain violates
        zero_ok = check_thermodynamic_efficiency([0.0, 0.3], [0.0, 0.5]; names = [:a, :b])
        @test zero_ok.valid
        @test zero_ok.efficiencies == [0.0, 0.6]

        zero_bad = check_thermodynamic_efficiency([0.1, 0.3], [0.0, 0.5]; names = [:a, :b])
        @test !zero_bad.valid
        @test zero_bad.violations == [:a]
        @test isinf(zero_bad.max_efficiency)
    end

    @testset "flow_network_from_ode" begin
        # Shared-pool 3-compartment ODE model at steady state (R, x1, x2)
        function pool_flux_spec(u; I_in = 2.0, delta = 1.0, c1 = 0.35, c2 = 0.35, rho = 0.0)
            x1, x2, R = u[1], u[2], u[3]
            U1 = c1 * x1 * R
            U2 = c2 * x2 * R
            F = [
                0.0 U1 U2;
                rho * U1 0.0 0.0;
                rho * U2 0.0 0.0
            ]
            IN = [I_in, 0.0, 0.0]
            EX = [delta * R, 0.0, 0.0]
            RESP = [0.0, (1.0 - rho) * U1, (1.0 - rho) * U2]
            return (
                flows = F, inputs = IN, exports = EX, respirations = RESP,
                names = [:R, :x1, :x2], living = [false, true, true],
            )
        end

        # Exact equilibrium for I_in = 2.0, delta = 1.0, c1 = c2 = 0.35, rho = 0.0
        # R* = I_in / (delta + c1*x1 + c2*x2)
        x1_eq, x2_eq = 1.0, 1.2
        R_eq = 2.0 / (1.0 + 0.35 * x1_eq + 0.35 * x2_eq)
        u_eq = [x1_eq, x2_eq, R_eq]

        net = flow_network_from_ode(u -> pool_flux_spec(u; rho = 0.0), u_eq)
        @test net isa FlowNetwork
        @test net.names == [:R, :x1, :x2]
        @test net.living == [false, true, true]
        @test is_balanced(net; atol = 1.0e-12)

        # Auto-closure of respirations when omitted in NamedTuple / 3-Tuple
        net_closed = flow_network_from_ode(
            u -> begin
                s = pool_flux_spec(u; rho = 0.5)
                (flows = s.flows, inputs = s.inputs, exports = s.exports)
            end,
            [1.0, 1.2, 2.0 / (1.0 + 0.5 * (0.35 * 1.0 + 0.35 * 1.2))];
            names = [:R, :x1, :x2], living = [false, true, true],
        )
        @test is_balanced(net_closed; atol = 1.0e-12)
        @test ena_metrics(net_closed).finn_cycling_index > 0.0

        # 4-tuple and FlowNetwork pass-through overloads
        net_tup = flow_network_from_ode(
            u -> begin
                s = pool_flux_spec(u)
                (s.flows, s.inputs, s.exports, s.respirations)
            end,
            u_eq;
            names = [:R, :x1, :x2], living = [false, true, true],
        )
        @test net_tup.flows ≈ net.flows

        net_id = flow_network_from_ode(_ -> net, u_eq)
        @test net_id.flows ≈ net.flows

        # Direct matrix/vector overload
        s0 = pool_flux_spec(u_eq)
        net_direct = flow_network_from_ode(
            s0.flows, s0.inputs, s0.exports, s0.respirations;
            names = s0.names, living = s0.living, efficiencies = [1.0, 0.4, 0.35],
        )
        @test is_balanced(net_direct; atol = 1.0e-12)

        # Thermodynamic efficiency guard throws ThermodynamicError when e_i > 1
        @test_throws ThermodynamicError flow_network_from_ode(
            u -> pool_flux_spec(u), u_eq;
            efficiencies = [1.0, 1.5, 0.5],
        )
        @test_throws ThermodynamicError flow_network_from_ode(
            u -> pool_flux_spec(u), u_eq;
            gains = [1.0, 1.6, 1.5], uptakes = [1.0, 0.35, 0.35],
        )
        # Non-strict mode warns instead of throwing
        net_warn = @test_logs (:warn, r"thermodynamic efficiency guard") flow_network_from_ode(
            u -> pool_flux_spec(u), u_eq;
            efficiencies = [1.0, 1.5, 0.5],
            strict_thermodynamics = false,
        )
        @test net_warn isa FlowNetwork

        # Negative flows or negative equilibrium state throw ThermodynamicError
        @test_throws ThermodynamicError flow_network_from_ode(
            u -> pool_flux_spec(u), [-0.5, 1.0, 1.0],
        )
        @test_throws ThermodynamicError flow_network_from_ode(
            [0.0 -0.2; 0.0 0.0], [1.0, 0.0], [1.0, 0.0], [0.0, 0.0],
        )

        # Outflows exceeding inflows (negative implied respiration) throw ThermodynamicError
        @test_throws ThermodynamicError flow_network_from_ode(
            [0.0 2.0; 0.0 0.0], [1.0, 0.0], [0.0, 3.0], nothing,
        )

        # Unbalanced explicit flows throw MassBalanceError when check_balance = true
        @test_throws MassBalanceError flow_network_from_ode(
            [0.0 0.5; 0.0 0.0], [2.0, 0.0], [0.5, 0.1], [0.0, 0.4];
            check_balance = true,
        )
        net_unbal = flow_network_from_ode(
            [0.0 0.5; 0.0 0.0], [2.0, 0.0], [0.5, 0.1], [0.0, 0.4];
            check_balance = false,
        )
        @test !is_balanced(net_unbal)
    end

    @testset "window_of_vitality" begin
        # 1. Cone Spring is classically vital (A/C ≈ 0.4175, near peak robustness 1/e)
        cs = make_cone_spring_network()
        ena_cs = ena_metrics(cs)
        wov_ena = window_of_vitality(ena_cs)
        wov_net = window_of_vitality(cs)
        @test wov_ena.relative_ascendency ≈ ena_cs.relative_ascendency atol = 1.0e-12
        @test wov_ena.robustness ≈ -ena_cs.relative_ascendency * log(ena_cs.relative_ascendency) atol = 1.0e-12
        @test wov_ena.normalized_robustness ≈ MathConstants.e * wov_ena.robustness atol = 1.0e-12
        @test wov_ena.channel_entropy ≈ wov_net.channel_entropy atol = 1.0e-10
        @test wov_ena.in_window
        @test !wov_ena.channel_collapse
        @test !wov_ena.masked_collapse
        @test wov_ena.status === :vital
        @test wov_ena.active_consumers == 3
        @test isempty(wov_ena.extirpated_consumers)
        @test occursin("WindowOfVitality", sprint(show, wov_ena))

        # 2. Balanced two-consumer shared pool with recycling (habitat restoration regime):
        #    high H_channels and A/C inside the Window of Vitality -> :vital
        net_hab = flow_network_from_ode(
            [0.0 0.72 0.78; 0.18 0.0 0.0; 0.20 0.0 0.0],
            [1.62, 0.0, 0.0],
            [0.50, 0.0, 0.12],
            [0.0, 0.54, 0.46];
            names = [:R, :x1, :x2], living = [false, true, true],
        )
        wov_hab = window_of_vitality(ena_metrics(net_hab))
        @test wov_hab.channel_entropy > 0.99
        @test wov_hab.normalized_channel_entropy > 0.99
        @test wov_hab.in_window
        @test !wov_hab.channel_collapse
        @test !wov_hab.masked_collapse
        @test wov_hab.status === :vital

        # 3. Single-species extirpation (focal spillover): high A/C masks H_channels == 0 collapse
        net_focal = flow_network_from_ode(
            [0.0 1.2 0.0; 0.0 0.0 0.0; 0.0 0.0 0.0],
            [1.6, 0.0, 0.0],
            [0.4, 0.0, 0.0],
            [0.0, 1.2, 0.0];
            names = [:R, :x1, :x2], living = [false, true, true],
        )
        ena_focal = ena_metrics(net_focal)
        wov_focal = window_of_vitality(ena_focal)
        wov_focal_net = window_of_vitality(net_focal)
        @test ena_focal.relative_ascendency > 0.65
        @test wov_focal.channel_entropy == 0.0
        @test wov_focal.channel_collapse
        @test wov_focal.masked_collapse
        @test wov_focal.status === :masked_collapse
        @test wov_focal.extirpated_consumers == [:x2]
        @test wov_focal_net.status === :masked_collapse
        @test wov_focal_net.extirpated_consumers == [:x2]

        # 4. Recycling lowers A/C back inside [0.22, 0.65], yet extirpation STILL triggers :masked_collapse
        net_focal_rec = flow_network_from_ode(
            [0.0 1.2 0.0; 0.6 0.0 0.0; 0.0 0.0 0.0],
            [1.0, 0.0, 0.0],
            [0.4, 0.0, 0.0],
            [0.0, 0.6, 0.0];
            names = [:R, :x1, :x2], living = [false, true, true],
        )
        wov_rec = window_of_vitality(ena_metrics(net_focal_rec))
        @test wov_rec.in_window
        @test wov_rec.channel_entropy == 0.0
        @test wov_rec.channel_collapse
        @test wov_rec.masked_collapse
        @test wov_rec.status === :masked_collapse

        # 5. Hyper-specialized without consumer collapse vs. under-organized
        wov_hyper = window_of_vitality(ena_metrics(net_hab); upper = 0.40)
        @test !wov_hyper.channel_collapse
        @test wov_hyper.status === :hyper_specialized

        wov_under = window_of_vitality(ena_cs; lower = 0.50, upper = 0.80)
        @test !wov_under.channel_collapse
        @test wov_under.status === :under_organized

        # 6. Explicit consumer selection (Symbols & Ints) and EcopathBalance dispatch
        wov_sym = window_of_vitality(ena_metrics(net_hab); consumers = [:x1, :x2])
        wov_idx = window_of_vitality(ena_metrics(net_hab); consumers = [2, 3])
        @test wov_sym.channel_entropy ≈ wov_idx.channel_entropy atol = 1.0e-12

        bal = balance_ecopath(make_coastal_ecopath_model())
        wov_bal = window_of_vitality(bal)
        @test wov_bal isa WindowOfVitality
        @test wov_bal.active_consumers >= 2
    end
end
