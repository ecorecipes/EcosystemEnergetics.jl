@testset "Ecopath mass-balance and L1 rebalancing" begin
    m = make_coastal_ecopath_model()
    @test n_groups(m) == 6
    @test n_fleets(m) == 2
    @test group_names(m) == [:phytoplankton, :zooplankton, :forage_fish, :demersal_fish,
                             :apex_predators, :detritus]

    bal = balance_ecopath(m)
    @test all(x -> 0.0 <= x <= 1.0, bal.ee)
    @test all(>=(0.0), bal.respiration)
    @test all(i -> bal.ge[i] < 1.0, 2:5)
    @test bal.ee[1] ≈ (450.0 * 0.88 + 60.0 * 0.15) / (12.0 * 90.0) atol = 1e-12
    @test bal.respiration[2] ≈ 450.0 * 0.8 - 125.0 atol = 1e-12

    # Mixed missing biomass and missing EE solve recovers exact baseline!
    groups_mixed = [EcopathGroup(:phytoplankton; role=:producer, biomass=12.0, pb=90.0),
                    EcopathGroup(:zooplankton; role=:consumer, biomass=missing, pb=25.0,
                                 qb=90.0,
                                 ee=bal.ee[2], gs=0.2),
                    EcopathGroup(:forage_fish; role=:consumer, biomass=missing, pb=2.4,
                                 qb=10.0,
                                 ee=bal.ee[3], gs=0.2),
                    EcopathGroup(:demersal_fish; role=:consumer, biomass=3.5, pb=0.85,
                                 qb=4.0, gs=0.2),
                    EcopathGroup(:apex_predators; role=:consumer, biomass=0.6, pb=0.35,
                                 qb=2.0, gs=0.2),
                    EcopathGroup(:detritus; role=:detritus, biomass=missing)]
    m_mixed = EcopathModel(groups_mixed, m.diet; landings=m.landings, discards=m.discards,
                           fleet_names=m.fleet_names)
    bal_mixed = balance_ecopath(m_mixed)
    @test bal_mixed.biomass[1:5] ≈ bal.biomass[1:5] atol = 1e-11
    @test bal_mixed.ee ≈ bal.ee atol = 1e-11
    @test bal_mixed.biomass[6] ≈ bal_mixed.detritus_inflow[6] atol = 1e-11

    # Overdetermined exact consistency passes, inconsistent fails with MassBalanceError.
    groups_over = [EcopathGroup(:phytoplankton; role=:producer, biomass=12.0, pb=90.0,
                                ee=bal.ee[1]),
                   EcopathGroup(:zooplankton; role=:consumer, biomass=5.0, pb=25.0, qb=90.0,
                                ee=bal.ee[2], gs=0.2),
                   EcopathGroup(:forage_fish; role=:consumer, biomass=6.0, pb=2.4, qb=10.0,
                                ee=bal.ee[3], gs=0.2),
                   EcopathGroup(:demersal_fish; role=:consumer, biomass=3.5, pb=0.85,
                                qb=4.0,
                                ee=bal.ee[4], gs=0.2),
                   EcopathGroup(:apex_predators; role=:consumer, biomass=0.6, pb=0.35,
                                qb=2.0,
                                ee=bal.ee[5], gs=0.2),
                   EcopathGroup(:detritus; role=:detritus, biomass=40.0)]
    bal_over = balance_ecopath(EcopathModel(groups_over, m.diet; landings=m.landings,
                                            discards=m.discards))
    @test bal_over.biomass ≈ bal.biomass atol = 1e-12

    groups_bad_over = copy(groups_over)
    groups_bad_over[1] = EcopathGroup(:phytoplankton; role=:producer, biomass=12.0, pb=90.0,
                                      ee=0.95)
    @test_throws MassBalanceError balance_ecopath(EcopathModel(groups_bad_over, m.diet;
                                                               landings=m.landings,
                                                               discards=m.discards))

    # Error paths: underdetermined, EE > 1, negative respiration (ThermodynamicError).
    groups_under = copy(m.groups)
    groups_under[2] = EcopathGroup(:zooplankton; role=:consumer, biomass=missing, pb=25.0,
                                   qb=90.0, ee=missing)
    @test_throws MassBalanceError balance_ecopath(EcopathModel(groups_under, m.diet))

    m_overfished = make_coastal_ecopath_model(; forage_landings_scale=3.0)
    err_ee = try
        balance_ecopath(m_overfished)
        nothing
    catch e
        e
    end
    @test err_ee isa MassBalanceError
    @test :forage_fish in err_ee.groups

    groups_thermo = [EcopathGroup(:p; role=:producer, biomass=10.0, pb=20.0),
                     EcopathGroup(:c; role=:consumer, biomass=2.0, pb=9.0, qb=10.0, gs=0.2),
                     EcopathGroup(:d; role=:detritus, biomass=10.0)]
    @test_throws ThermodynamicError balance_ecopath(EcopathModel(groups_thermo,
                                                                 [0 0 0; 1 0 0; 0 0 0]))

    # Multiple detritus pools + diet import + net migration + biomass accumulation.
    g_multi = [EcopathGroup(:phyto; role=:producer, biomass=10.0, pb=50.0,
                            biomass_accumulation=5.0),
               EcopathGroup(:fish; role=:consumer, biomass=4.0, pb=2.0, qb=10.0, gs=0.2,
                            net_migration=-1.0),
               EcopathGroup(:pelagic_det; role=:detritus, biomass=20.0),
               EcopathGroup(:benthic_det; role=:detritus, biomass=30.0)]
    d_multi = [0.0 0 0 0; 0.6 0 0.2 0.1; 0 0 0 0; 0 0 0 0] # 0.1 diet import
    dfate = [0.7 0.3; 0.5 0.5; 0.0 0.4; 0.0 0.0]
    m_multi = EcopathModel(g_multi, d_multi; detritus_fate=dfate,
                           landings=[0.0, 3.0, 0.0, 0.0],
                           import_detritus=[0.0, 0.0, 2.0, 1.0])
    bal_multi = balance_ecopath(m_multi)
    @test is_balanced(FlowNetwork(bal_multi); atol=1e-10)
    @test bal_multi.inputs[2] ≈ 40.0 * 0.1 + 1.0 atol = 1e-12 # diet import + immigration

    # Solver-agnostic JuMP L1 rebalancing restores strict mass balance on overfished model!
    prog = rebalance_ecopath_program(m_overfished; ee_max=0.95)
    @test prog isa EcopathRebalanceProgram
    reb = rebalance_ecopath(prog; optimizer=HiGHS.Optimizer)
    @test reb isa EcopathRebalanceResult
    @test reb.status === :optimal
    @test reb.objective_value > 0.0
    @test all(x -> 0.0 <= x <= 0.95 + 1e-8, reb.balance.ee)
    @test is_balanced(FlowNetwork(reb.balance); atol=1e-9)

    # Tables.jl & Base.show
    @test Tables.istable(typeof(bal))
    rows = collect(Tables.rows(bal))
    @test length(rows) == 6
    @test rows[1].name === :phytoplankton
    @test occursin("EcopathBalance", sprint(show, bal))
    @test occursin("| group |", sprint(show, MIME("text/markdown"), bal))
    @test occursin("<table>", sprint(show, MIME("text/html"), bal))
end
