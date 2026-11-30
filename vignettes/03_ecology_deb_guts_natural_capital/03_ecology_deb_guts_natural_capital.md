# Standard DEB, GUTS-RED Ecotoxicology, and Weitzman Declining Discounting in Natural Capital Decisions
Simon Frost

- [About this case study](#about-this-case-study)
- [Part 1: Kooijman (2010) Standard DEB across food
  levels](#part-1-kooijman-2010-standard-deb-across-food-levels)
- [Part 2: Jager et al. (2011) GUTS-RED-SD
  vs. GUTS-RED-IT](#part-2-jager-et-al-2011-guts-red-sd-vs-guts-red-it)
- [Part 3: Weitzman (1998) declining discounting and coastal
  natural-capital
  decisions](#part-3-weitzman-1998-declining-discounting-and-coastal-natural-capital-decisions)
  - [Multi-service coastal wetland decision problem in
    `DecisionAnalysis.jl`](#multi-service-coastal-wetland-decision-problem-in-decisionanalysisjl)
- [References](#references)

## About this case study

Ecosystem energetics spans scales from individual organismal metabolism
to century-scale societal valuation of ecosystem services. This case
study integrates three foundational frameworks implemented in
`EcosystemEnergetics.jl`:

1.  **Standard Dynamic Energy Budget (DEB) theory** (**Kooijman 2010**,
    *Dynamic Energy Budget Theory for Metabolic Organisation*, 3rd ed.):
    kappa-rule energy allocation across reserve ($E$), structural length
    ($L$), maturation ($E_H$), and reproduction ($E_R$), recovering
    exact von Bertalanffy scaling $L_\infty(f) = f L_m$ across food
    levels $f$.
2.  **Reduced General Unified Threshold model of Survival (GUTS-RED)**
    (**Jager et al. 2011**, *Environ. Sci. Technol.* 45:2529–2540;
    **EFSA 2018**): contrasting Stochastic Death (`GUTS-RED-SD`) and
    Individual Tolerance (`GUTS-RED-IT`) under pulsed toxicant exposures
    and deriving exact time-dependent $LC_{50}(t)$ curves.
3.  **Declining certainty-equivalent social discounting** (**Weitzman
    1998**, *JEEM* 36:201–208; **Arrow et al. 2013**): demonstrating how
    persistent uncertainty in future discount rates drives the forward
    rate $r_{\mathrm{CE}}(t)$ monotonically down toward $\min_k r_k$,
    shifting multi-service coastal natural-capital decisions when wired
    live into `DecisionAnalysis.jl`.

## Part 1: Kooijman (2010) Standard DEB across food levels

Under the kappa-rule, a constant fraction $\kappa \in (0, 1)$ of
mobilised reserve flux $\dot{p}_C$ pays somatic maintenance
$\dot{p}_S = [\dot{p}_M] L^3$ and structural growth
$\dot{p}_G = \kappa \dot{p}_C - \dot{p}_S$, while
$(1 - \kappa)\dot{p}_C$ funds maturity maintenance
$\dot{p}_J = \dot{k}_J E_H$ and either maturation ($E_H < E_H^p$) or
reproduction ($E_H \ge E_H^p$). At constant scaled functional response
$f$, structural length follows exact von Bertalanffy growth toward
$L_\infty(f) = f L_m$.

``` julia
using EcosystemEnergetics
using DecisionAnalysis
using Plots
include(joinpath("..", "_common.jl"))

food_levels = [0.4, 0.6, 0.8, 1.0]
deb_sims = Dict{Float64,DEBSimulation}()
deb_rows = Vector{Any}()
for fval in food_levels
    m = StandardDEB(; f=fval)
    cp = deb_compound_parameters(m)
    sim = simulate_deb(m; tspan=(0.0, 500.0), dt=0.2)
    deb_sims[fval] = sim
    # Verify instantaneous kappa-rule conservation at t = 250 d
    mid = div(length(sim.times), 2)
    fl = deb_fluxes(m, [sim.E[mid], sim.L[mid], sim.E_H[mid], sim.E_R[mid]])
    flux_err = abs(fl.p_C - ((fl.p_S + fl.p_G) + (fl.p_J + fl.p_R)))
    push!(deb_rows,
          [fval, cp.L_inf, sim.L[end], sim.puberty_time === nothing ? "-" : sim.puberty_time,
           sim.E_R[end], flux_err])
end

md_table(["Food level f", "Asymptote L_inf (cm)", "L(500 d) (cm)", "Puberty age (d)",
          "Repro. buffer E_R(500 d) (J)", "Flux balance err."],
         deb_rows; digits=3)
```

| Food level f | Asymptote L_inf (cm) | L(500 d) (cm) | Puberty age (d) | Repro. buffer E_R(500 d) (J) | Flux balance err. |
|:---|---:|---:|---:|---:|---:|
| 0.4 | 0.4 | 0.284 | \- | 0 | 0 |
| 0.6 | 0.6 | 0.396 | 401.6 | 25.746 | 0 |
| 0.8 | 0.8 | 0.501 | 286.4 | 115 | 0 |
| 1 | 1 | 0.6 | 228 | 243.963 | 0 |

``` julia
plt_deb = Plots.plot(layout=(1, 2), size=(760, 340))
for fval in food_levels
    s = deb_sims[fval]
    Plots.plot!(plt_deb[1], s.times, s.L; label="f = $fval")
    Plots.plot!(plt_deb[2], s.times, s.E_R; label="f = $fval")
end
Plots.plot!(plt_deb[1]; title="Structural Growth L(t)", xlabel="Age (days)",
            ylabel="Length L (cm)", legend=:bottomright)
Plots.plot!(plt_deb[2]; title="Cumulative Reproduction Buffer E_R(t)", xlabel="Age (days)",
            ylabel="Energy (J)", legend=:topleft)
png_figure(plt_deb)
```

![](03_ecology_deb_guts_natural_capital_files/figure-commonmark/cell-3-output-1.png)

Lowering food availability from $f = 1.0$ to $f = 0.6$ delays puberty
from `228.0 d` to `401.6 d` and sharply reduces reproductive output
(`244.0 J` vs. `25.7 J`); at $f = 0.4$ the organism does not reach
puberty within 500 days.

## Part 2: Jager et al. (2011) GUTS-RED-SD vs. GUTS-RED-IT

Toxicant pulses distinguish the two reduced GUTS mechanisms sharply:
under **Stochastic Death (`:sd`)**, every survivor faces ongoing hazard
while scaled damage $D_w(t) > z_w$, so repeated pulses cause cumulative
additional mortality; under **Individual Tolerance (`:it`)**, survival
depends only on the running maximum damage
$M_w(t) = \max_{\tau \le t} D_w(\tau)$, so a second pulse that does not
exceed the first pulse’s peak causes no additional toxicant mortality.

``` julia
gsd = GUTSModel(; variant=:sd, kd=0.5, hb=0.01, bw=0.4, zw=1.0)
git = GUTSModel(; variant=:it, kd=0.5, hb=0.01, mw=2.0, beta=3.0)

# Two-pulse exposure profile (4.0 units during [0, 2] d and [5, 7] d)
pulse_conc(t) = ((0.0 <= t <= 2.0) || (5.0 <= t <= 7.0)) ? 4.0 : 0.0
sim_sd_p = simulate_guts(gsd, pulse_conc; tspan=(0.0, 10.0), dt=0.01)
sim_it_p = simulate_guts(git, pulse_conc; tspan=(0.0, 10.0), dt=0.01)

lc_days = [1.0, 2.0, 4.0, 7.0, 14.0, 30.0]
lc_sd = [guts_lc50(gsd, t) for t in lc_days]
lc_it = [guts_lc50(git, t) for t in lc_days]

md_table(["Exposure duration (d)", "LC50 GUTS-RED-SD", "LC50 GUTS-RED-IT"],
         [[lc_days[k], lc_sd[k], lc_it[k]] for k in eachindex(lc_days)]; digits=4)
```

| Exposure duration (d) | LC50 GUTS-RED-SD | LC50 GUTS-RED-IT |
|:----------------------|-----------------:|-----------------:|
| 1                     |          12.4388 |            5.083 |
| 2                     |            4.766 |            3.164 |
| 4                     |           2.2969 |            2.313 |
| 7                     |           1.5568 |           2.0623 |
| 14                    |           1.2047 |           2.0018 |
| 30                    |           1.0763 |                2 |

``` julia
plt_guts = Plots.plot(layout=(1, 2), size=(760, 340))
Plots.plot!(plt_guts[1], sim_sd_p.times, sim_sd_p.survival; label="GUTS-RED-SD",
            color=:crimson)
Plots.plot!(plt_guts[1], sim_it_p.times, sim_it_p.survival; label="GUTS-RED-IT",
            color=:steelblue)
Plots.plot!(plt_guts[1], sim_sd_p.times, sim_sd_p.concentration ./ 4.0;
            label="Exposure pulse (scaled)", color=:gray, linestyle=:dot, fillrange=0,
            fillalpha=0.12)
Plots.plot!(plt_guts[1]; title="Pulsed Exposure Survival S(t)", xlabel="Time (days)",
            ylabel="Survival probability", ylims=(0.0, 1.05), legend=:bottomleft)

t_lc = collect(0.5:0.5:30.0)
Plots.plot!(plt_guts[2], t_lc, [guts_lc50(gsd, t) for t in t_lc]; label="GUTS-RED-SD",
            color=:crimson)
Plots.plot!(plt_guts[2], t_lc, [guts_lc50(git, t) for t in t_lc]; label="GUTS-RED-IT",
            color=:steelblue)
Plots.plot!(plt_guts[2]; title="Time-Dependent LC50(t)", xlabel="Exposure duration (days)",
            ylabel="LC50 concentration", legend=:topright)
png_figure(plt_guts)
```

![](03_ecology_deb_guts_natural_capital_files/figure-commonmark/cell-5-output-1.png)

## Part 3: Weitzman (1998) declining discounting and coastal natural-capital decisions

Weitzman (1998) proved that when the future discount rate is uncertain
and persistent across states $r_k$ with probabilities $p_k$, society
should discount certainty-equivalent flows by the expected discount
factor $A(t) = \sum_k p_k e^{-r_k t}$, whose instantaneous forward rate
$r_{\mathrm{CE}}(t) = -A'(t) / A(t)$ declines monotonically from
$\mathbb{E}[r]$ at $t = 0$ toward the **lowest possible rate**
$\min_k r_k$ in the far-distant future.

``` julia
rates = [0.01, 0.02, 0.04, 0.06]
weights = [0.25, 0.25, 0.25, 0.25]
horizons = [0.0, 10.0, 25.0, 50.0, 100.0, 200.0, 500.0]

w_rows = Vector{Any}()
for t in horizons
    w = weitzman_discount(rates, weights, t)
    push!(w_rows,
          [t, constant_discount(w.expected_rate, t), w.factor,
           100.0 * w.forward_rate, 100.0 * w.average_rate])
end

md_table(["Horizon t (yr)", "Constant factor (r = 3.25%)", "Weitzman factor A(t)",
          "Forward rate r_CE (%)", "Yield rate (%)" ],
         w_rows; digits=4)
```

| Horizon t (yr) | Constant factor (r = 3.25%) | Weitzman factor A(t) | Forward rate r_CE (%) | Yield rate (%) |
|:---|---:|---:|---:|---:|
| 0 | 1 | 1 | 3.25 | 3.25 |
| 10 | 0.7225 | 0.7357 | 2.8941 | 3.0697 |
| 25 | 0.4437 | 0.4941 | 2.4298 | 2.8202 |
| 50 | 0.1969 | 0.2899 | 1.8821 | 2.4766 |
| 100 | 0.0388 | 0.131 | 1.3868 | 2.0325 |
| 200 | 0.0015 | 0.0385 | 1.1257 | 1.6286 |
| 500 | 0 | 0.0017 | 1.0067 | 1.2759 |

### Multi-service coastal wetland decision problem in `DecisionAnalysis.jl`

Consider an illustrative 100-year coastal wetland management choice
comparing three policies measured in comparable index units per year
(provisioning `fisheries`, regulating `blue_carbon` sequestration and
`storm_protection`, and cultural `recreation`):

- `:status_quo`: ongoing coastal drainage with slowly eroding wetland
  services.
- `:hard_engineering`: high near-term storm protection via seawalls, low
  carbon and fishery recovery.
- `:wetland_restoration`: modest near-term opportunity cost followed by
  rising century-scale blue-carbon, nursery-fishery, and
  coastal-protection flows.

We evaluate all three policies across four competing discount-rate
beliefs using `natural_capital_decision_problem` and inspect optimal
choices and the Expected Value of Perfect Information (`evpi`) directly
in `DecisionAnalysis.jl`:

``` julia
ts = collect(0.0:1.0:100.0)
acc_sq = EcosystemServiceAccount([
    EcosystemServiceFlow(:fisheries, :provisioning, ts, 10.0 .* exp.(-0.015 .* ts); unit="index/yr"),
    EcosystemServiceFlow(:blue_carbon, :regulating, ts, 2.5 .* exp.(-0.02 .* ts); unit="index/yr"),
    EcosystemServiceFlow(:storm_protection, :regulating, ts, 6.0 .* exp.(-0.015 .* ts); unit="index/yr"),
    EcosystemServiceFlow(:recreation, :cultural, ts, fill(3.0, length(ts)); unit="index/yr"),
]; name=:status_quo)

acc_hard = EcosystemServiceAccount([
    EcosystemServiceFlow(:fisheries, :provisioning, ts, 8.0 .* exp.(-0.01 .* ts); unit="index/yr"),
    EcosystemServiceFlow(:blue_carbon, :regulating, ts, fill(1.0, length(ts)); unit="index/yr"),
    EcosystemServiceFlow(:storm_protection, :regulating, ts, fill(14.0, length(ts)); unit="index/yr"),
    EcosystemServiceFlow(:recreation, :cultural, ts, fill(2.5, length(ts)); unit="index/yr"),
]; name=:hard_engineering)

acc_restore = EcosystemServiceAccount([
    EcosystemServiceFlow(:fisheries, :provisioning, ts, 2.5 .+ 13.5 .* (1.0 .- exp.(-0.025 .* ts)); unit="index/yr"),
    EcosystemServiceFlow(:blue_carbon, :regulating, ts, 0.5 .+ 13.5 .* (1.0 .- exp.(-0.025 .* ts)); unit="index/yr"),
    EcosystemServiceFlow(:storm_protection, :regulating, ts, 2.0 .+ 14.0 .* (1.0 .- exp.(-0.025 .* ts)); unit="index/yr"),
    EcosystemServiceFlow(:recreation, :cultural, ts, 2.0 .+ 4.0 .* (1.0 .- exp.(-0.03 .* ts)); unit="index/yr"),
]; name=:wetland_restoration)

schedules = [
    :const_6pct => ConstantDiscountSchedule(0.06; name=:const_6pct),
    :const_3_25pct => ConstantDiscountSchedule(0.0325; name=:const_3_25pct),
    :weitzman => WeitzmanSchedule(rates, weights; name=:weitzman),
    :const_1pct => ConstantDiscountSchedule(0.01; name=:const_1pct),
]

dp_nc = natural_capital_decision_problem(
    [:status_quo => acc_sq,
     :hard_engineering => acc_hard,
     :wetland_restoration => acc_restore],
    schedules;
    baseline=:status_quo)

res_eu = DecisionAnalysis.decide(dp_nc, DecisionAnalysis.MaxExpectedUtility())
res_mr = DecisionAnalysis.decide(dp_nc, DecisionAnalysis.MinimaxRegret())
evpi_val = DecisionAnalysis.evpi(dp_nc)

md_table(["Policy", "r = 6%", "r = 3.25%", "Weitzman", "r = 1%"],
         [[dp_nc.payoff.actions[a], dp_nc.payoff.Q[a, 1], dp_nc.payoff.Q[a, 2],
           dp_nc.payoff.Q[a, 3], dp_nc.payoff.Q[a, 4]] for a in 1:3];
         digits=1)
```

| Policy                | r = 6% | r = 3.25% | Weitzman | r = 1% |
|:----------------------|-------:|----------:|---------:|-------:|
| `status_quo`          |  294.5 |     470.1 |    547.6 |  856.3 |
| `hard_engineering`    |  405.3 |     703.2 |      864 | 1452.1 |
| `wetland_restoration` |  337.8 |     763.2 |   1061.8 | 2052.7 |

``` julia
md_table(["Decision summary", "Result"],
         [["MaxExpectedUtility chosen policy", first(res_eu.chosen)],
          ["MinimaxRegret chosen policy", first(res_mr.chosen)],
          ["Expected Value of Perfect Information (EVPI)", evpi_val]];
         digits=2)
```

| Decision summary                             |                Result |
|:---------------------------------------------|----------------------:|
| MaxExpectedUtility chosen policy             | `wetland_restoration` |
| MinimaxRegret chosen policy                  | `wetland_restoration` |
| Expected Value of Perfect Information (EVPI) |                 16.87 |

Under a high constant discount rate (`6%`), `:hard_engineering`
outperforms `:wetland_restoration` because near-term seawall protection
dominates heavily discounted distant flows, whereas under both Weitzman
declining discounting and low constant discounting (`1%`),
`:wetland_restoration` dominates decisively — illustrating how ignoring
discount-rate uncertainty systematically biases decisions against
long-lived natural capital.

``` julia
t_disc = collect(0.0:2.0:250.0)
plt_nc = Plots.plot(layout=(1, 2), size=(760, 340))
Plots.plot!(plt_nc[1], t_disc, [100.0 * weitzman_discount(rates, weights, t).forward_rate for t in t_disc];
            label="Weitzman forward r_CE(t)", color=:steelblue)
Plots.plot!(plt_nc[1], t_disc, [100.0 * weitzman_discount(rates, weights, t).average_rate for t in t_disc];
            label="Weitzman yield rate", color=:darkorange, linestyle=:dash)
Plots.hline!(plt_nc[1], [1.0]; label="Asymptote min r_k (1%)", color=:forestgreen,
             linestyle=:dot)
Plots.hline!(plt_nc[1], [3.25]; label="Prior mean E[r] (3.25%)", color=:gray,
             linestyle=:dashdot)
Plots.plot!(plt_nc[1]; title="Weitzman (1998) Declining Rates", xlabel="Horizon t (years)",
            ylabel="Discount rate (% yr^-1)", ylims=(0.5, 4.0), legend=:topright)

v_const = natural_capital_npv(acc_restore, ConstantDiscountSchedule(0.0325; name=:const))
v_weitz = natural_capital_npv(acc_restore, WeitzmanSchedule(rates, weights; name=:weitz))
cats = [:provisioning, :regulating, :cultural]
x_pos = 1:3
Plots.bar!(plt_nc[2], x_pos .- 0.18, [v_const.category_npvs[c] for c in cats];
           bar_width=0.34, label="Constant 3.25%", color=:slategray)
Plots.bar!(plt_nc[2], x_pos .+ 0.18, [v_weitz.category_npvs[c] for c in cats];
           bar_width=0.34, label="Weitzman declining", color=:steelblue)
Plots.plot!(plt_nc[2]; xticks=(x_pos, ["Provisioning", "Regulating", "Cultural"]),
            title="Restoration NPV by Service Category", ylabel="Discounted NPV (index)",
            legend=:topleft)
png_figure(plt_nc)
```

![](03_ecology_deb_guts_natural_capital_files/figure-commonmark/cell-9-output-1.png)

## References

- Arrow, K., Cropper, M., Gollier, C., Groom, B., Heal, G., Newell, R.,
  Nordhaus, W., Pindyck, R., Pizer, W., Portney, P., Sterner, T.,
  Tol, R. S. J. & Weitzman, M. L. (2013). Determining benefits and costs
  for future generations. *Science*, 341, 349–350.
- EFSA Panel on Plant Protection Products and their Residues (2018).
  Scientific opinion on the state of the art of
  Toxicokinetic/Toxicodynamic (TKTD) effect models for regulatory risk
  assessment of pesticides for aquatic organisms. *EFSA Journal*, 16,
  e05377.
- Jager, T., Albert, C., Preuss, T. G. & Ashauer, R. (2011). General
  Unified Threshold Model of Survival — a toxicokinetic–toxicodynamic
  framework for ecotoxicology. *Environmental Science & Technology*, 45,
  2529–2540.
- Kooijman, S. A. L. M. (2010). *Dynamic Energy Budget Theory for
  Metabolic Organisation* (3rd ed.). Cambridge University Press.
- Weitzman, M. L. (1998). Why the far-distant future should be
  discounted at its lowest possible rate. *Journal of Environmental
  Economics and Management*, 36, 201–208.
