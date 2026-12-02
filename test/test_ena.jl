@testset "Ecological Network Analysis (ENA)" begin
    cs = make_cone_spring_network()
    @test n_compartments(cs) == 5
    @test is_balanced(cs; atol = 1.0e-12)
    @test maximum(abs, flow_balance_residuals(cs)) == 0.0

    # Classic Cone Spring ENA metrics (Tilly 1968; Ulanowicz 1986; NetIndices::Conesprings)
    ena = ena_metrics(cs)
    @test ena.total_throughflow ≈ 30626.0 atol = 1.0e-10
    @test ena.total_throughput ≈ 42445.0 atol = 1.0e-10
    @test ena.finn_cycling_index ≈ 0.0919389893384205 atol = 1.0e-10
    @test ena.finn_cycling_index_throughput ≈ 0.0663381667446923 atol = 1.0e-10
    @test ena.average_path_length ≈ 2.59125137490481 atol = 1.0e-10
    @test ena.ami ≈ 1.33644682592282 atol = 1.0e-10
    @test ena.ascendency ≈ 56725.485526294 atol = 1.0e-8
    @test ena.capacity ≈ 135864.7319117875 atol = 1.0e-8
    @test ena.overhead ≈ 79139.2463854935 atol = 1.0e-8
    @test ena.relative_ascendency ≈ 0.417514425768153 atol = 1.0e-10
    @test ena.connectance ≈ 0.4 atol = 1.0e-12
    @test ena.link_density ≈ 3.6 atol = 1.0e-12

    # Base-e logarithm scaling identity: A_e = A_2 * log(2)
    ena_nat = ena_metrics(cs; base = MathConstants.e)
    @test ena_nat.ascendency ≈ ena.ascendency * log(2.0) atol = 1.0e-8
    @test ena_nat.relative_ascendency ≈ ena.relative_ascendency atol = 1.0e-12

    # Trophic levels & omnivory index
    ts = trophic_levels(cs)
    @test ts.trophic_level ≈ [1.0, 1.0, 2.0, 2.03145973154362, 3.03145973154362] atol = 1.0e-10
    @test ts.omnivory_index ≈ [0.0, 0.0, 0.0, 0.0304700168348273, 0.0] atol = 1.0e-10
    @test Tables.istable(typeof(ts))
    @test length(collect(Tables.rows(ts))) == 5

    # Lindeman spine canonical aggregation
    sp = lindeman_spine(cs)
    @test sp.levels == [1, 2, 3, 4]
    @test vec(sum(sp.canonical_matrix; dims = 1)) ≈ ones(5) atol = 1.0e-12
    mean_tl = Float64[sum(k * sp.canonical_matrix[k, i] for k in sp.levels) for i in 1:5]
    @test mean_tl ≈ ts.trophic_level atol = 1.0e-12
    @test sp.transfers[1] ≈ 5205.0 + 2309.0 atol = 1.0e-10

    # Mixed Trophic Impact: classic 3-level trophic cascade (Plant -> Herbivore -> Carnivore)
    chain_F = [0.0 50.0 0.0; 0.0 0.0 10.0; 0.0 0.0 0.0]
    chain_IN = [100.0, 0.0, 0.0]
    chain_EX = [30.0, 15.0, 4.0]
    chain_R = [20.0, 25.0, 6.0]
    chain = FlowNetwork(
        chain_F, chain_IN, chain_EX, chain_R;
        names = [:plant, :herbivore, :carnivore]
    )
    mti_chain = mixed_trophic_impact(chain)
    @test mti_chain.direct_impact[1, 2] > 0.0   # plant helps herbivore
    @test mti_chain.direct_impact[2, 1] < 0.0   # herbivore hurts plant
    @test mti_chain.direct_impact[3, 2] < 0.0   # carnivore hurts herbivore
    @test mti_chain.total_impact[3, 1] > 0.0    # trophic cascade: carnivore indirectly helps plant!
    @test mti_chain.total_impact[3, 3] < 0.0    # negative self-feedback via prey depletion

    # Direct EcopathBalance dispatch & Base.show
    bal = balance_ecopath(make_coastal_ecopath_model())
    ena_cm = ena_metrics(bal)
    @test ena_cm.trophic.trophic_level[1] == 1.0
    @test ena_cm.trophic.trophic_level[6] == 1.0
    @test ena_cm.trophic.trophic_level[5] > ena_cm.trophic.trophic_level[4] >
        ena_cm.trophic.trophic_level[3] > ena_cm.trophic.trophic_level[2] > 1.0
    @test occursin("ENAMetrics", sprint(show, ena))
    @test occursin("| metric |", sprint(show, MIME("text/markdown"), ena))
    @test occursin("<table>", sprint(show, MIME("text/html"), ena))
end
