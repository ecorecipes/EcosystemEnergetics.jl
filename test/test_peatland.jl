@testset "Peatland ecohydrology, GHG carbon balance & Clymo (1984) accumulation" begin
    model = PeatlandWaterTableModel()
    @test model.co2_slope_t_per_ha_yr_per_cm == 0.27
    @test model.co2_intercept_t_per_ha_yr == -4.5
    @test model.ch4_max_kg_per_ha_yr == 180.0
    @test model.ch4_decay_per_cm == 0.08
    @test model.gwp100_ch4 == 27.2
    @test occursin("PeatlandWaterTableModel", sprint(show, model))

    @testset "Evans et al. (2021) WTD-CO2/CH4 trade-off & interior rewetting optimum" begin
        r_flood = peatland_carbon_balance(model, 0.0)
        r_opt = peatland_carbon_balance(model, 5.0)
        r_mid = peatland_carbon_balance(model, 10.0)
        r_drain = peatland_carbon_balance(model, 40.0)

        # Deep drainage: strong CO2 source, near-zero CH4, high positive net GHG, carbon loss
        @test r_drain.co2_flux_tCO2_ha_yr ≈ -4.5 + 0.27 * 40.0 atol = 1e-12
        @test r_drain.co2_flux_tCO2_ha_yr > 5.0
        @test r_drain.ch4_flux_kgCH4_ha_yr < 10.0
        @test r_drain.net_ghg_tCO2e_ha_yr > 6.0
        @test r_drain.net_carbon_balance_tC_ha_yr < 0.0

        # Flooded surface (wtd = 0): strong CO2 uptake, high CH4 offsetting CO2 uptake
        @test r_flood.co2_flux_tCO2_ha_yr == -4.5
        @test r_flood.ch4_flux_kgCH4_ha_yr == 180.0
        @test r_flood.ch4_co2e_tCO2e_ha_yr ≈ 0.180 * 27.2 atol = 1e-12
        @test r_flood.net_ghg_tCO2e_ha_yr ≈
              r_flood.co2_flux_tCO2_ha_yr +
              r_flood.ch4_co2e_tCO2e_ha_yr atol = 1e-12
        @test r_flood.net_carbon_balance_tC_ha_yr > 0.0

        # Intermediate rewetting WTD minimizes net_ghg_tCO2e_ha_yr vs flooded & deeply drained
        @test r_opt.net_ghg_tCO2e_ha_yr < r_flood.net_ghg_tCO2e_ha_yr
        @test r_opt.net_ghg_tCO2e_ha_yr < r_drain.net_ghg_tCO2e_ha_yr
        @test r_mid.net_ghg_tCO2e_ha_yr < r_drain.net_ghg_tCO2e_ha_yr
        @test r_opt.net_carbon_balance_tC_ha_yr > 0.0

        # Analytical minimum wtd* = log(lambda * ch4_co2e_0 / slope) / lambda
        ch4_co2e_0 = (model.ch4_max_kg_per_ha_yr * 1e-3) * model.gwp100_ch4
        wtd_star = log(model.ch4_decay_per_cm * ch4_co2e_0 /
                       model.co2_slope_t_per_ha_yr_per_cm) / model.ch4_decay_per_cm
        @test 0.0 < wtd_star < 15.0
        r_star = peatland_carbon_balance(model, wtd_star)
        grid = collect(0.0:0.5:50.0)
        res_vec = peatland_carbon_balance(model, grid)
        @test length(res_vec) == length(grid)
        @test all(r -> r.net_ghg_tCO2e_ha_yr >= r_star.net_ghg_tCO2e_ha_yr - 1e-12, res_vec)

        # Inundated wtd < 0 clamps to flooded surface boundary
        r_inund = peatland_carbon_balance(model, -5.0)
        @test r_inund.wtd_cm == -5.0
        @test r_inund.co2_flux_tCO2_ha_yr == r_flood.co2_flux_tCO2_ha_yr
        @test r_inund.ch4_flux_kgCH4_ha_yr == r_flood.ch4_flux_kgCH4_ha_yr

        # Exact stoichiometric NECB check
        expected_necb = -r_opt.co2_flux_tCO2_ha_yr * (12.0 / 44.0) -
                        (r_opt.ch4_flux_kgCH4_ha_yr * 1e-3) * (12.0 / 16.0) -
                        r_opt.doc_export_tC_ha_yr
        @test r_opt.net_carbon_balance_tC_ha_yr ≈ expected_necb atol = 1e-13
    end

    @testset "Clymo (1984) exact analytical catotelm input & asymptotic mass" begin
        # Intact / rewetted WTD <= acrotelm_depth_m * 100 uses baseline acrotelm_depth_m
        r_intact = peatland_carbon_balance(model, 10.0)
        m_a = 10.0 * model.bulk_density_kg_m3 * model.carbon_fraction *
              model.acrotelm_depth_m
        tau_a = m_a / model.acrotelm_npp_tC_per_ha_yr
        p_c_exact = model.acrotelm_npp_tC_per_ha_yr * exp(-model.acrotelm_decay_yr * tau_a)
        m_inf_exact = p_c_exact / model.catotelm_decay_yr

        @test r_intact.clymo_catotelm_input_tC_ha_yr ≈ p_c_exact atol = 1e-13
        @test r_intact.clymo_asymptotic_mass_tC_ha ≈ m_inf_exact atol = 1e-10

        # Deep drainage (wtd = 40 cm > 25 cm) thickens aerated acrotelm and lowers p_c
        r_deep = peatland_carbon_balance(model, 40.0)
        tau_deep = (10.0 * model.bulk_density_kg_m3 * model.carbon_fraction * 0.40) /
                   model.acrotelm_npp_tC_per_ha_yr
        p_c_deep = model.acrotelm_npp_tC_per_ha_yr *
                   exp(-model.acrotelm_decay_yr * tau_deep)
        @test r_deep.clymo_catotelm_input_tC_ha_yr ≈ p_c_deep atol = 1e-13
        @test r_deep.clymo_asymptotic_mass_tC_ha ≈ p_c_deep / model.catotelm_decay_yr atol = 1e-10
        @test r_deep.clymo_catotelm_input_tC_ha_yr < r_intact.clymo_catotelm_input_tC_ha_yr
        @test r_deep.clymo_asymptotic_mass_tC_ha < r_intact.clymo_asymptotic_mass_tC_ha
    end

    @testset "peatland_to_flow_network -> ena_metrics integration" begin
        for wtd in (0.0, 5.0, 15.0, 40.0)
            net = peatland_to_flow_network(model, wtd)
            @test net isa FlowNetwork
            @test n_compartments(net) == 3
            @test net.names == [:vegetation, :acrotelm, :catotelm]
            @test net.living == [true, false, false]
            @test is_balanced(net; atol=1e-12)

            ena = ena_metrics(net)
            @test ena isa ENAMetrics
            @test isfinite(ena.total_throughflow) && ena.total_throughflow > 0.0
            @test isfinite(ena.total_throughput) && ena.total_throughput > 0.0
            @test isfinite(ena.ascendency) && ena.ascendency > 0.0
            @test ena.capacity >= ena.ascendency
            @test 0.0 <= ena.relative_ascendency <= 1.0
        end

        # Drained peatland exhibits higher total respiratory dissipation than rewetted peatland
        net_rewet = peatland_to_flow_network(model, 5.0)
        net_drain = peatland_to_flow_network(model, 40.0)
        @test sum(net_drain.respirations) > sum(net_rewet.respirations)
        @test net_drain.inputs[3] > 0.0  # legacy peat carbon mobilization
        @test net_rewet.exports[3] > 0.0 # net long-term catotelm burial
    end

    @testset "peatland_service_account -> natural_capital_npv integration" begin
        horizon = 51 # years 0..50
        sched_opt = fill(5.0, horizon)
        sched_flood = fill(0.0, horizon)
        sched_bau = fill(40.0, horizon)

        acc_opt = peatland_service_account(model, sched_opt; area_ha=100.0,
                                           carbon_price=80.0, baseline_wtd_cm=40.0)
        acc_flood = peatland_service_account(model, sched_flood; area_ha=100.0,
                                             carbon_price=80.0, baseline_wtd_cm=40.0)
        acc_bau = peatland_service_account(model, sched_bau; area_ha=100.0,
                                           carbon_price=80.0, baseline_wtd_cm=40.0)

        @test acc_opt isa EcosystemServiceAccount
        @test acc_opt.flows[1].name === :peatland_ghg_avoidance
        @test acc_opt.flows[1].category === :regulating

        rates = [0.01, 0.02, 0.04, 0.06]
        weights = [0.25, 0.25, 0.25, 0.25]
        w_sched = WeitzmanSchedule(rates, weights)
        c_sched = ConstantDiscountSchedule(0.0325)

        val_opt_w = natural_capital_npv(acc_opt, w_sched)
        val_opt_c = natural_capital_npv(acc_opt, c_sched)
        val_flood_w = natural_capital_npv(acc_flood, w_sched)
        val_bau_w = natural_capital_npv(acc_bau, w_sched)

        @test val_bau_w.total_npv ≈ 0.0 atol = 1e-12
        @test val_opt_w.total_npv > val_flood_w.total_npv > 0.0
        @test val_opt_w.total_npv > val_opt_c.total_npv # Weitzman declining rate boosts long-term NPV
        @test val_opt_w.category_npvs[:regulating] ≈ val_opt_w.total_npv atol = 1e-12

        # Tables.jl & show interface
        r0 = peatland_carbon_balance(model, 5.0)
        @test Tables.istable(typeof(r0))
        @test length(collect(Tables.rows(r0))) == 1
        @test occursin("PeatlandCarbonResult", sprint(show, r0))

        # Input validation
        @test_throws ArgumentError PeatlandWaterTableModel(co2_slope_t_per_ha_yr_per_cm=-0.1)
        @test_throws ArgumentError PeatlandWaterTableModel(catotelm_decay_yr=0.0)
        @test_throws ArgumentError PeatlandWaterTableModel(carbon_fraction=1.5)
        @test_throws ArgumentError peatland_carbon_balance(model, NaN)
        @test_throws ArgumentError peatland_service_account(model, Float64[])
        @test_throws ArgumentError peatland_service_account(model, [5.0, 5.0]; area_ha=0.0)
        @test_throws ArgumentError peatland_service_account(model, [5.0, 5.0];
                                                            carbon_price=-10.0)
    end
end
