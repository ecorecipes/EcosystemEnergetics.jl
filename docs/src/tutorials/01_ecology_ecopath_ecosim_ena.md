# Ecological Network Analysis of Cone Spring and Ecopath–Ecosim Foraging-Arena Food Webs
Simon Frost

- [About this case study](#about-this-case-study)
- [Part 1: Tilly (1968) / Ulanowicz (1986) Cone Spring
  network](#part-1-tilly-1968--ulanowicz-1986-cone-spring-network)
  - [Trophic structure, Lindeman spine, and Mixed Trophic
    Impact](#trophic-structure-lindeman-spine-and-mixed-trophic-impact)
- [Part 2: Coastal marine Ecopath mass balance and L1
  rebalancing](#part-2-coastal-marine-ecopath-mass-balance-and-l1-rebalancing)
- [Part 3: Ecosim foraging-arena dynamics — donor vs. predator
  control](#part-3-ecosim-foraging-arena-dynamics--donor-vs-predator-control)
  - [Closed-loop ecosystem MSE via
    `AdaptiveManagement`](#closed-loop-ecosystem-mse-via-adaptivemanagement)
- [References](#references)

## About this case study

Whole-ecosystem energetic analysis asks two complementary questions: how
energy and matter circulate through a steady-state food web, and how
that web responds dynamically when fisheries or environmental forcing
perturb it. Two foundational traditions answer these questions:

1.  **Ecological Network Analysis (ENA)** — pioneered by **Tilly
    (1968)**, **Finn (1976)**, **Ulanowicz (1986)**, and **Ulanowicz &
    Puccia (1990)** — characterises steady-state compartment flow
    networks via Total System Throughflow ($\mathrm{TST}$), Total System
    Throughput ($T_{\cdot\cdot}$), the Finn Cycling Index
    ($\mathrm{FCI}$), Average Mutual Information ($\mathrm{AMI}$),
    system Ascendency ($A$), Development Capacity ($C$), System Overhead
    ($\Phi = C - A$), Lindeman trophic aggregation, and Mixed Trophic
    Impact ($\mathrm{MTI}$).
2.  **Ecopath with Ecosim (EwE)** — developed by **Christensen & Pauly
    (1992)**, **Walters, Christensen & Pauly (1997)**, and **Pauly,
    Christensen & Walters (2000)** — couples a mass-balanced
    steady-state food web directly to foraging-arena dynamic biomass
    equations governed by prey–predator vulnerability multipliers
    $v_{ij} \ge 1$.

In the first half of this case study we replicate the classic **Cone
Spring** 5-compartment ecosystem of Tilly (1968) and Ulanowicz (1986)
(`kcal m⁻² yr⁻¹`), confirming exact parity with the published network
indices and R `NetIndices`. In the second half we build an illustrative
6-group, 2-fleet coastal marine Ecopath food web, demonstrate
solver-agnostic `JuMP` L1 rebalancing on an over-fished perturbation,
compare donor-controlled ($v = 1.2$) versus predator-controlled
($v = 10.0$) Ecosim harvest cascades, linearise both regimes with
`ResilienceCore.linearise`, and run closed-loop Management Strategy
Evaluation via `AdaptiveManagement`.

## Part 1: Tilly (1968) / Ulanowicz (1986) Cone Spring network

Cone Spring, Iowa is a cold freshwater spring studied by Tilly (1968,
*Ecological Monographs* 38:169–197) and adopted by Ulanowicz (1986,
*Growth and Development: Ecosystems Phenomenology*) as the canonical
benchmark of Ecological Network Analysis. All five compartments
(`Plants`, `Detritus`, `Bacteria`, `Det_Feeders`, and `Carnivores`)
satisfy exact steady-state energy balance
($\text{inflow}_i = \text{outflow}_i$ in
$\text{kcal m}^{-2}\text{ yr}^{-1}$).

``` julia
using EcosystemEnergetics
using AdaptiveManagement
using HiGHS
using LinearAlgebra
using Plots
using ResilienceCore
include(joinpath("..", "_common.jl"))

# Tilly (1968) / Ulanowicz (1986) Cone Spring flows (kcal m^-2 yr^-1).
# Entry F[i, j] is the flow FROM compartment i TO compartment j.
cs_names = [:Plants, :Detritus, :Bacteria, :Det_Feeders, :Carnivores]
cs_F = Float64[
    0.0 8881.0 0.0 0.0 0.0;
    0.0 0.0 5205.0 2309.0 0.0;
    0.0 1600.0 0.0 75.0 0.0;
    0.0 200.0 0.0 0.0 370.0;
    0.0 167.0 0.0 0.0 0.0
]
cs_IN = Float64[11184.0, 635.0, 0.0, 0.0, 0.0]
cs_EX = Float64[300.0, 860.0, 255.0, 0.0, 0.0]
cs_R = Float64[2003.0, 3109.0, 3275.0, 1814.0, 203.0]
cs_living = Bool[true, false, true, true, true]

cone_spring = FlowNetwork(cs_F, cs_IN, cs_EX, cs_R; names=cs_names, living=cs_living)
cs_ena = ena_metrics(cone_spring)
cs_mti = mixed_trophic_impact(cone_spring)
```

    MixedTrophicImpact([:Plants, :Detritus, :Bacteria, :Det_Feeders, :Carnivores], [0.0 0.7734041626752591 … 0.0 0.0; -0.9673238209345387 0.0 … 0.6176630754739197 -1.0; … ; 0.0 -0.2583173647564615 … 0.0 1.0; 0.0 0.01454323782983541 … -0.6491228070175439 0.0], [-0.37061995805228365 0.383139492723569 … 0.2953422203184225 -0.08779727240514656; -0.4792060554345652 -0.5046063737253977 … 0.381873067888351 -0.11352055838625129; … ; 0.06534265493482845 -0.06754992849416282 … -0.44613692354339685 0.6214130049507658; -0.049384615222956785 0.051052826524261484 … -0.35397148404577355 -0.4050243105700351], [0.0 0.7734041626752591 … 0.0 0.0; 0.0 0.0 … 0.9685402684563759 0.0; … ; 0.0 0.01741705129321606 … 0.0 1.0; 0.0 0.01454323782983541 … 0.0 0.0], [0.0 0.9673238209345387 … 0.0 0.0; 0.0 0.0 … 0.2757344160496776 0.0; … ; 0.0 0.3508771929824561 … 0.0 0.6491228070175439; 0.0 1.0 … 0.0 0.0])

Every compartment is balanced to exact zero residual
(`max |in - out| = 0.0`), and the whole-system ENA indices replicate
Ulanowicz (1986) and R `NetIndices 1.4.4.1`:

``` julia
md_table(["Metric", "EcosystemEnergetics.jl", "Published / NetIndices reference"],
         [["Total System Throughflow (TST)", cs_ena.total_throughflow, 30626.0],
          ["Total System Throughput (T..)", cs_ena.total_throughput, 42445.0],
          ["Cycled Throughflow (TSTc)", cs_ena.cycled_throughflow, 2815.723],
          ["Finn Cycling Index (FCI)", cs_ena.finn_cycling_index, 0.0919],
          ["Average Path Length (APL)", cs_ena.average_path_length, 2.5913],
          ["Average Mutual Information (AMI, bits)", cs_ena.ami, 1.3364],
          ["Ascendency (A, kcal-bits)", cs_ena.ascendency, 56725.486],
          ["Development Capacity (C, kcal-bits)", cs_ena.capacity, 135864.732],
          ["System Overhead (Phi = C - A)", cs_ena.overhead, 79139.246],
          ["Relative Ascendency (A / C)", cs_ena.relative_ascendency, 0.4175]];
         digits=4)
```

| Metric | EcosystemEnergetics.jl | Published / NetIndices reference |
|:---|---:|---:|
| Total System Throughflow (TST) | 30626 | 30626 |
| Total System Throughput (T..) | 42445 | 42445 |
| Cycled Throughflow (TSTc) | 2815.7235 | 2815.723 |
| Finn Cycling Index (FCI) | 0.0919 | 0.0919 |
| Average Path Length (APL) | 2.5913 | 2.5913 |
| Average Mutual Information (AMI, bits) | 1.3364 | 1.3364 |
| Ascendency (A, kcal-bits) | 56725.4855 | 56725.486 |
| Development Capacity (C, kcal-bits) | 135864.7319 | 135864.732 |
| System Overhead (Phi = C - A) | 79139.2464 | 79139.246 |
| Relative Ascendency (A / C) | 0.4175 | 0.4175 |

### Trophic structure, Lindeman spine, and Mixed Trophic Impact

Detritus and plants occupy trophic level `1.0`, bacteria feed
exclusively on detritus (`TL = 2.0`), detritus feeders are slightly
omnivorous (`TL = 2.0315`, `OI = 0.0305` from eating both detritus and
bacteria), and carnivores sit one level above (`TL = 3.0315`). The
canonical Lindeman spine decomposes every compartment into discrete
integer trophic levels whose expected value recovers `TL` identically:

``` julia
cs_tl = cs_ena.trophic
cs_sp = cs_ena.lindeman
md_table(["Compartment", "Throughflow", "Cycling eff.", "Trophic level", "Omnivory index"],
         [[cs_names[i], cs_ena.throughflow[i], cs_ena.cycling_efficiencies[i],
           cs_tl.trophic_level[i], cs_tl.omnivory_index[i]] for i in 1:5];
         digits=4)
```

| Compartment   | Throughflow | Cycling eff. | Trophic level | Omnivory index |
|:--------------|------------:|-------------:|--------------:|---------------:|
| `Plants`      |       11184 |            0 |             1 |              0 |
| `Detritus`    |       11483 |       0.1713 |             1 |              0 |
| `Bacteria`    |        5205 |       0.1448 |             2 |              0 |
| `Det_Feeders` |        2384 |       0.0371 |        2.0315 |         0.0305 |
| `Carnivores`  |         370 |       0.0172 |        3.0315 |              0 |

``` julia
labelled_table("Impacting / Impacted", cs_names, cs_names, cs_mti.total_impact; digits=3)
```

| Impacting / Impacted | `Plants` | `Detritus` | `Bacteria` | `Det_Feeders` | `Carnivores` |
|:---|---:|---:|---:|---:|---:|
| `Plants` | -0.371 | 0.383 | 0.054 | 0.295 | -0.088 |
| `Detritus` | -0.479 | -0.505 | 0.07 | 0.382 | -0.114 |
| `Bacteria` | 0.233 | -0.241 | -0.035 | -0.167 | 0.074 |
| `Det_Feeders` | 0.065 | -0.068 | -0.033 | -0.446 | 0.621 |
| `Carnivores` | -0.049 | 0.051 | 0.022 | -0.354 | -0.405 |

Notice the indirect trophic cascade in the Mixed Trophic Impact matrix:
increasing `Carnivores` suppresses `Det_Feeders` (`-0.354`) while
indirectly releasing `Bacteria` (`+0.022`) and `Detritus` (`+0.051`),
whereas `Carnivores` exert strong negative self-feedback (`-0.405`) via
depletion of their sole prey.

``` julia
plt_cs = Plots.plot(layout=(1, 2), size=(760, 340))
Plots.bar!(plt_cs[1], ["Ascendency\n(A)", "Overhead\n(Phi)", "Capacity\n(C)"],
           [cs_ena.ascendency, cs_ena.overhead, cs_ena.capacity] ./ 1e3;
           color=[:steelblue, :goldenrod, :slategray], legend=false,
           ylabel="10^3 kcal-bits m^-2 yr^-1", title="Cone Spring Information Budget")
Plots.heatmap!(plt_cs[2], string.(cs_names), string.(cs_names), cs_mti.total_impact;
               c=:RdBu, clims=(-0.65, 0.65), yflip=true, xrotation=30,
               title="Mixed Trophic Impact (MTI)", xlabel="Impacted", ylabel="Impacting")
png_figure(plt_cs)
```

![](01_ecology_ecopath_ecosim_ena_files/figure-commonmark/cell-6-output-1.png)

## Part 2: Coastal marine Ecopath mass balance and L1 rebalancing

We now construct an illustrative 6-group, 2-fleet coastal marine food
web (`phytoplankton`, `zooplankton`, `forage_fish`, `demersal_fish`,
`apex_predators`, `detritus`, harvested by `pelagic_fleet` and
`demersal_fleet`; units `t km⁻²` and `yr⁻¹`).

``` julia
groups = [
    EcopathGroup(:phytoplankton; role=:producer, biomass=12.0, pb=90.0),
    EcopathGroup(:zooplankton; role=:consumer, biomass=5.0, pb=25.0, qb=90.0, gs=0.2),
    EcopathGroup(:forage_fish; role=:consumer, biomass=6.0, pb=2.4, qb=10.0, gs=0.2),
    EcopathGroup(:demersal_fish; role=:consumer, biomass=3.5, pb=0.85, qb=4.0, gs=0.2),
    EcopathGroup(:apex_predators; role=:consumer, biomass=0.6, pb=0.35, qb=2.0, gs=0.2),
    EcopathGroup(:detritus; role=:detritus, biomass=40.0),
]
diet = Float64[
    0.00 0.00 0.00 0.00 0.00 0.00;
    0.88 0.00 0.00 0.00 0.00 0.12;
    0.15 0.77 0.00 0.00 0.00 0.08;
    0.00 0.22 0.58 0.00 0.00 0.20;
    0.00 0.00 0.48 0.52 0.00 0.00;
    0.00 0.00 0.00 0.00 0.00 0.00
]
landings = Float64[
    0.00 0.00;
    0.00 0.00;
    2.40 0.10;
    0.05 0.85;
    0.02 0.04;
    0.00 0.00
]
discards = Float64[
    0.00 0.00;
    0.00 0.00;
    0.15 0.05;
    0.02 0.08;
    0.01 0.01;
    0.00 0.00
]

coastal_model = EcopathModel(groups, diet; landings, discards,
                             fleet_names=[:pelagic_fleet, :demersal_fleet])
coastal_bal = balance_ecopath(coastal_model)
coastal_bal
```

**EcopathBalance (6 groups, total B = 67.1)**

| group          |     role |    B |  P/B |  Q/B |       EE |      GE |     R |
|:---------------|---------:|-----:|-----:|-----:|---------:|--------:|------:|
| phytoplankton  | producer | 12.0 | 90.0 |  0.0 |    0.375 |     0.0 |   0.0 |
| zooplankton    | consumer |  5.0 | 25.0 | 90.0 |  0.39424 | 0.27778 | 235.0 |
| forage_fish    | consumer |  6.0 |  2.4 | 10.0 |  0.79139 |    0.24 |  33.6 |
| demersal_fish  | consumer |  3.5 | 0.85 |  4.0 |  0.54588 |  0.2125 | 8.225 |
| apex_predators | consumer |  0.6 | 0.35 |  2.0 |  0.38095 |   0.175 |  0.75 |
| detritus       | detritus | 40.0 |  0.0 |  0.0 | 0.071581 |     0.0 |   0.0 |

When empirical landings estimates are noisy or over-harvested — here
tripling forage-fish landings so that forage-fish demand exceeds its
production (`EE > 1`) — `balance_ecopath` raises `MassBalanceError`, and
`rebalance_ecopath` solves a solver-agnostic `JuMP` L1
minimal-adjustment LP to restore strict mass and thermodynamic balance:

``` julia
landings_over = copy(landings)
landings_over[3, :] .*= 3.0
overfished_model = EcopathModel(groups, diet; landings=landings_over, discards,
                                fleet_names=[:pelagic_fleet, :demersal_fleet])
rebalanced = rebalance_ecopath(overfished_model; optimizer=HiGHS.Optimizer, ee_max=0.95)
md_table(["Group", "Original P/B", "Rebalanced P/B", "Relative P/B adj.", "Rebalanced EE"],
         [[coastal_bal.names[i], coastal_bal.pb[i], rebalanced.balance.pb[i],
           rebalanced.pb_adjustments[i], rebalanced.balance.ee[i]] for i in 1:5];
         digits=4)
```

| Group            | Original P/B | Rebalanced P/B | Relative P/B adj. | Rebalanced EE |
|:-----------------|-------------:|---------------:|------------------:|--------------:|
| `phytoplankton`  |           90 |             90 |                 0 |         0.375 |
| `zooplankton`    |           25 |             25 |                 0 |        0.3942 |
| `forage_fish`    |          2.4 |         2.8765 |            0.1985 |          0.95 |
| `demersal_fish`  |         0.85 |           0.85 |                 0 |        0.5459 |
| `apex_predators` |         0.35 |           0.35 |                 0 |         0.381 |

Only `forage_fish` production is adjusted (`+19.9%`), leaving all other
functional groups untouched (exact sparse L1 minimum adjustment,
objective `0.1985`).

## Part 3: Ecosim foraging-arena dynamics — donor vs. predator control

Calibrating `EcosimModel` from `coastal_bal` guarantees zero baseline
drift (`‖dB/dt(B*)‖∞ < 1e-13`) for any vulnerability setting $v \ge 1$.
We compare two contrasting foraging-arena assumptions under a sustained
fishing intensification (`pelagic_fleet × 2.0`, `demersal_fleet × 1.5`)
over 30 years:

- **Donor-controlled (`v = 1.2`)**: prey refuge exchange tightly limits
  maximum predation rates, damping trophic cascades.
- **Predator-controlled (`v = 10.0`)**: near-Lotka–Volterra mass action
  amplifies top-down release when demersal fish and apex predators are
  fished down.

``` julia
em_donor = EcosimModel(coastal_bal; vulnerabilities=1.2)
em_pred = EcosimModel(coastal_bal; vulnerabilities=10.0)

# Exact zero-drift equilibrium verification & ResilienceCore Jacobian stability
op_donor = ResilienceCore.linearise(em_donor)
op_pred = ResilienceCore.linearise(em_pred)

sim_donor = simulate_ecosim(em_donor; tspan=(0.0, 30.0), dt=0.05,
                            fleet_schedule=[2.0, 1.5])
sim_pred = simulate_ecosim(em_pred; tspan=(0.0, 30.0), dt=0.05,
                           fleet_schedule=[2.0, 1.5])

md_table(["Foraging regime", "Baseline drift", "Resilience (-Re lambda_1)",
          "Reactivity", "30-yr Total Yield", "Final Forage B/B0", "Final Apex B/B0"],
         [["Donor-controlled (v = 1.2)", norm(ecosim_rhs(em_donor, em_donor.initial_biomass), Inf),
           ResilienceCore.resilience(op_donor), ResilienceCore.reactivity(op_donor),
           sim_donor.total_yield, sim_donor.relative_biomass[3],
           sim_donor.relative_biomass[5]],
          ["Predator-controlled (v = 10.0)", norm(ecosim_rhs(em_pred, em_pred.initial_biomass), Inf),
           ResilienceCore.resilience(op_pred), ResilienceCore.reactivity(op_pred),
           sim_pred.total_yield, sim_pred.relative_biomass[3],
           sim_pred.relative_biomass[5]]];
         digits=4)
```

| Foraging regime | Baseline drift | Resilience (-Re lambda_1) | Reactivity | 30-yr Total Yield | Final Forage B/B0 | Final Apex B/B0 |
|:---|---:|---:|---:|---:|---:|---:|
| Donor-controlled (v = 1.2) | 0 | 0.3048 | 2.54 | 174.1542 | 0.8547 | 0.5627 |
| Predator-controlled (v = 10.0) | 0 | 0.0362 | 14.8956 | 191.2207 | 0.9187 | 0.0285 |

``` julia
fish_idx = [3, 4, 5]
fish_lbls = ["Forage fish", "Demersal fish", "Apex predators"]
plt_eco = Plots.plot(layout=(1, 2), size=(760, 340), ylims=(0.0, 1.5))
for (k, idx) in enumerate(fish_idx)
    Plots.plot!(plt_eco[1], sim_donor.times,
                sim_donor.biomass[:, idx] ./ coastal_bal.biomass[idx];
                label=fish_lbls[k])
    Plots.plot!(plt_eco[2], sim_pred.times,
                sim_pred.biomass[:, idx] ./ coastal_bal.biomass[idx];
                label=fish_lbls[k])
end
Plots.hline!(plt_eco[1], [1.0]; linestyle=:dash, color=:gray, label="")
Plots.hline!(plt_eco[2], [1.0]; linestyle=:dash, color=:gray, label="")
Plots.plot!(plt_eco[1]; title="Donor-controlled (v = 1.2)", xlabel="Year",
            ylabel="Relative biomass B(t) / B(0)", legend=:bottomleft)
Plots.plot!(plt_eco[2]; title="Predator-controlled (v = 10.0)", xlabel="Year",
            legend=:bottomleft)
png_figure(plt_eco)
```

![](01_ecology_ecopath_ecosim_ena_files/figure-commonmark/cell-10-output-1.png)

### Closed-loop ecosystem MSE via `AdaptiveManagement`

Finally, `ecosim_operating_model` wraps the multi-species Ecosim food
web directly into an `AdaptiveManagement.OperatingModel` spanning
vulnerability uncertainty ($v \in \{1.2, 5.0\}$), enabling closed-loop
evaluation of precautionary `HockeyStickHCR` versus fixed-rate
harvesting on `forage_fish`:

``` julia
om_coastal = ecosim_operating_model(em_donor; target_group=:forage_fish, fleet_index=1,
                                    dt=1.0, n_substeps=10,
                                    params=[(; vulnerabilities=1.2),
                                            (; vulnerabilities=5.0)],
                                    model_weights=[0.5, 0.5], name=:coastal_ecosim)
obs = AdaptiveManagement.ObservationErrorModel(; cv=0.2)
impl = AdaptiveManagement.ImplementationErrorModel(; cv=0.05)
mse_comp = AdaptiveManagement.compare_procedures(
    om_coastal,
    [:const_F_high => AdaptiveManagement.ConstantRateHCR(0.55),
     :const_F_mod => AdaptiveManagement.ConstantRateHCR(0.35),
     :hockey_stick => AdaptiveManagement.HockeyStickHCR(2.0, 5.0, 0.45)];
    obs_model=obs, impl_model=impl, horizon=25, n_replicates=12, seed=2026)
mse_comp
```

**MSEComparison (:coastal_ecosim, H=25, R=12)**

| procedure | mean_yield | yield_se | aav | p_above_bmsy | p_below_blim | collapse | term_B |
|:---|---:|---:|---:|---:|---:|---:|---:|
| const_F_high | 2.319 | 0.34535 | 0.29105 | 0.09 | 0.24 | 0.33333 | 3.6353 |
| const_F_mod | 1.5813 | 0.25194 | 0.26443 | 0.46 | 0.26667 | 0.33333 | 4.111 |
| hockey_stick | 1.972 | 0.28705 | 0.42045 | 0.25333 | 0.20667 | 0.33333 | 3.9699 |

## References

- Christensen, V. & Pauly, D. (1992). ECOPATH II — a software for
  balancing steady-state ecosystem models and calculating network
  characteristics. *Ecological Modelling*, 61, 169–185.
- Finn, J. T. (1976). Measures of ecosystem structure and function
  derived from analysis of flows. *Journal of Theoretical Biology*, 56,
  363–380.
- Pauly, D., Christensen, V. & Walters, C. (2000). Ecopath, Ecosim, and
  Ecospace as tools for evaluating ecosystem impact of fisheries. *ICES
  Journal of Marine Science*, 57, 697–706.
- Tilly, L. J. (1968). The structure and dynamics of Cone Spring.
  *Ecological Monographs*, 38, 169–197.
- Ulanowicz, R. E. (1986). *Growth and Development: Ecosystems
  Phenomenology*. Springer.
- Ulanowicz, R. E. & Puccia, C. J. (1990). Mixed trophic impacts in
  ecosystems. *Coenoses*, 5, 7–16.
- Walters, C., Christensen, V. & Pauly, D. (1997). Structuring dynamic
  models of exploited ecosystems from trophic mass-balance assessments.
  *Reviews in Fish Biology and Fisheries*, 7, 139–172.
