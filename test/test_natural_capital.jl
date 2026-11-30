@testset "Natural capital accounting and declining discounting" begin
    # Basic discount schedules
    @test constant_discount(0.03, 0.0) == 1.0
    @test constant_discount(0.03, 10.0) ≈ exp(-0.3) atol = 1e-14
    @test constant_discount(0.03, 10.0; discrete=true) ≈ 1.03^(-10.0) atol = 1e-14

    @test hyperbolic_discount(0.04, 0.0, 15.0) ≈ constant_discount(0.04, 15.0) atol = 1e-14
    @test hyperbolic_discount(0.04, 1e-8, 15.0) ≈ constant_discount(0.04, 15.0) atol = 1e-6
    @test hyperbolic_discount(0.04, 0.1, 50.0) > constant_discount(0.04, 50.0)

    @test ramsey_rate(0.01, 1.5, 0.02) ≈ 0.04 atol = 1e-15
    @test ramsey_discount(0.01, 1.5, 0.02, 20.0) ≈ exp(-0.8) atol = 1e-14

    # Weitzman (1998) declining certainty-equivalent discount rate
    rates = [0.01, 0.02, 0.04, 0.06]
    weights = [0.25, 0.25, 0.25, 0.25]
    w0 = weitzman_discount(rates, weights, 0.0)
    w50 = weitzman_discount(rates, weights, 50.0)
    w200 = weitzman_discount(rates, weights, 200.0)
    w5000 = weitzman_discount(rates, weights, 5000.0)

    @test w0.factor == 1.0
    @test w0.forward_rate ≈ 0.0325 atol = 1e-14
    @test w0.average_rate ≈ 0.0325 atol = 1e-14
    @test w0.forward_rate > w50.forward_rate > w200.forward_rate > w5000.forward_rate
    @test w5000.forward_rate ≈ 0.01 atol = 1e-12
    @test w5000.min_rate == 0.01
    # Jensen's inequality: certainty-equivalent discount factor exceeds factor at E[r]
    @test w50.factor > constant_discount(w0.expected_rate, 50.0)
    @test w200.factor > constant_discount(w0.expected_rate, 200.0)

    # EcosystemServiceAccount & natural_capital_npv
    ts = collect(0.0:1.0:100.0)
    f_fish = EcosystemServiceFlow(:fisheries, :provisioning, ts, fill(12.0, length(ts));
                                  unit="index/yr")
    f_carb = EcosystemServiceFlow(:blue_carbon, :regulating, ts, 4.0 .+ 0.12 .* ts;
                                  unit="index/yr")
    f_storm = EcosystemServiceFlow(:storm_protection, :regulating, ts,
                                   8.0 .* (1.0 .- exp.(-0.08 .* ts)); unit="index/yr")
    f_rec = EcosystemServiceFlow(:recreation, :cultural, ts, fill(3.0, length(ts));
                                 unit="index/yr")
    acc = EcosystemServiceAccount([f_fish, f_carb, f_storm, f_rec];
                                  name=:coastal_wetland)

    val_const = natural_capital_npv(acc, ConstantDiscountSchedule(0.0325; name=:const_325))
    val_weitz = natural_capital_npv(acc, WeitzmanSchedule(rates, weights; name=:weitzman))
    val_ram = natural_capital_npv(acc, RamseyDiscountSchedule(0.01, 1.5, 0.015))
    val_hyp = natural_capital_npv(acc, HyperbolicDiscountSchedule(0.0325, 0.05))
    val_disc = natural_capital_npv(acc, 0.0325; quadrature=:discrete)

    @test val_weitz.total_npv > val_const.total_npv
    @test val_hyp.total_npv > val_const.total_npv
    @test val_ram.total_npv > 0.0
    @test val_disc.total_npv > 0.0
    @test sum(values(val_weitz.category_npvs)) ≈ val_weitz.total_npv atol = 1e-11
    @test val_weitz.category_npvs[:regulating] ≈
          val_weitz.service_npvs[2] + val_weitz.service_npvs[3] atol = 1e-12

    @test Tables.istable(typeof(val_weitz))
    @test length(collect(Tables.rows(val_weitz))) == 4
    @test occursin("WeitzmanDiscount", sprint(show, w50))
    @test occursin("NaturalCapitalValuation", sprint(show, val_weitz))
    @test occursin("| service |", sprint(show, MIME("text/markdown"), val_weitz))
    @test occursin("<table>", sprint(show, MIME("text/html"), val_weitz))
end
