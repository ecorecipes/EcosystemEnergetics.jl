# Ecological Stoichiometry and Mass-Conserving NPZD Cycling (Loladze, Kuang & Elser 2000)
Simon Frost

- [About this case study](#about-this-case-study)
- [Part 1: Replicating Loladze, Kuang & Elser (2000) across light
  enrichment](#part-1-replicating-loladze-kuang--elser-2000-across-light-enrichment)
  - [Bifurcation diagram and representative
    trajectories](#bifurcation-diagram-and-representative-trajectories)
- [Part 2: Closed vs. open biogeochemical NPZD
  cycling](#part-2-closed-vs-open-biogeochemical-npzd-cycling)
- [References](#references)

## About this case study

Classical Lotka–Volterra and Rosenzweig–MacArthur predator–prey models
track a single currency (carbon or biomass), implicitly assuming that
food quality never varies. In pelagic ecosystems, however, primary
producers have highly plastic phosphorus-to-carbon (`P:C`) ratios while
consumers such as *Daphnia* maintain strict homeostatic stoichiometry
($\theta \approx 0.03\text{ mg P / mg C}$).

In a landmark paper, **Loladze, Kuang & Elser (2000)**, *“Stoichiometry
in producer–grazer systems: linking energy flow with element cycling”*,
*Bulletin of Mathematical Biology* 62:1137–1162
([doi:10.1006/bulm.2000.0201](https://doi.org/10.1006/bulm.2000.0201)),
showed that light enrichment ($K$, representing solar energy supply)
drives four distinct dynamical regimes:

1.  **Low light ($K \approx 0.25\text{–}0.45$)**: stable carbon-limited
    coexistence equilibrium.
2.  **Intermediate light ($K \approx 0.50\text{–}0.90$)**: supercritical
    Hopf bifurcation into sustained predator–prey limit cycles.
3.  **Moderately high light ($K \approx 0.95\text{–}1.75$)**:
    stoichiometric restabilisation — diluted algal phosphorus
    ($Q < \theta$) dampens oscillations back to a stable equilibrium
    whose grazer biomass *declines* as light rises (while coexisting
    with an unstable carbon-limited equilibrium).
4.  **High light ($K \ge 1.80$)**: deterministic grazer extinction
    (**paradox of energy enrichment**) as algal `P:C` falls too low to
    sustain *Daphnia* maintenance despite abundant carbon.

We replicate the complete light-enrichment bifurcation diagram of
Loladze, Kuang & Elser (2000) using `LoladzeModel`,
`loladze_equilibria`, and `ResilienceCore.linearise`, and then contrast
stoichiometric limitation with closed versus open biogeochemical mass
conservation in `NPZDModel`.

## Part 1: Replicating Loladze, Kuang & Elser (2000) across light enrichment

We use the exact Table 1 pelagic algae–*Daphnia* parameterisation of
Loladze, Kuang & Elser (2000): $b = 1.2\text{ d}^{-1}$,
$P_{\mathrm{tot}} = 0.025\text{ mg P L}^{-1}$, $q = 0.0038$,
$\theta = 0.03$, $c = 0.8\text{ d}^{-1}$, $a = 0.25\text{ mg C L}^{-1}$,
$\hat{e} = 0.8$, $d = 0.25\text{ d}^{-1}$, sweeping
$K \in [0.25, 2.0]\text{ mg C L}^{-1}$.

``` julia
using EcosystemEnergetics
using LinearAlgebra
using Plots
using ResilienceCore
using Statistics
include(joinpath("..", "_common.jl"))

K_grid = [0.25, 0.40, 0.55, 0.60, 0.80, 1.00, 1.25, 1.50, 1.75, 2.00]
rows = Vector{Any}()
for Kv in K_grid
    m = LoladzeModel(; K=Kv)
    eq = loladze_equilibrium(m)
    op = ResilienceCore.linearise(m, eq.state)
    sim = simulate_loladze(m; tspan=(0.0, 500.0), dt=0.05)
    tail = div(length(sim.times), 2):length(sim.times)
    y_min, y_max = extrema(view(sim.grazer, tail))
    push!(rows,
          [Kv, eq.regime, eq.state[1], eq.state[2], eq.quota,
           -ResilienceCore.resilience(op), ResilienceCore.isstable(op),
           y_max - y_min, sim.grazer_persisted])
end

md_table(["K (mg C/L)", "Selected regime", "x*", "y*", "Q* (P:C)",
          "Re(lambda_max)", "Stable?", "y cycle amp.", "Persisted?"],
         rows; digits=4)
```

| K (mg C/L) | Selected regime | x\* | y\* | Q\* (P:C) | Re(lambda_max) | Stable? | y cycle amp. | Persisted? |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.25 | `carbon_limited` | 0.1603 | 0.2209 | 0.1146 | -0.1434 | yes | 0 | yes |
| 0.4 | `carbon_limited` | 0.1603 | 0.3688 | 0.087 | -0.0999 | yes | 0 | yes |
| 0.55 | `carbon_limited` | 0.1603 | 0.4361 | 0.0744 | -0.0087 | yes | 0.0186 | yes |
| 0.6 | `carbon_limited` | 0.1603 | 0.451 | 0.0716 | 0.0115 | \- | 0.2267 | yes |
| 0.8 | `carbon_limited` | 0.1603 | 0.4921 | 0.0639 | 0.0672 | \- | 0.3709 | yes |
| 1 | `phosphorus_limited` | 0.6268 | 0.4908 | 0.0164 | -0.1098 | yes | 0 | yes |
| 1.25 | `phosphorus_limited` | 1.0352 | 0.3313 | 0.0145 | -0.1073 | yes | 0 | yes |
| 1.5 | `phosphorus_limited` | 1.3791 | 0.197 | 0.0138 | -0.0562 | yes | 0 | yes |
| 1.75 | `phosphorus_limited` | 1.7096 | 0.0679 | 0.0134 | -0.0168 | yes | 0.0006 | yes |
| 2 | `grazer_extinct` | 2 | 0 | 0.0125 | -0.013 | yes | 0.0017 | \- |

Notice how `ResilienceCore.linearise` detects the exact sign change of
the dominant eigenvalue’s real part: negative at $K = 0.40$ (`-0.0999`)
and $K = 0.55$ (`-0.0087`), crossing into positive values at
$K = 0.60\text{–}0.80$ (`+0.0115` to `+0.0672`, where the supercritical
Hopf limit cycle opens up with grazer amplitude up to `0.37 mg C L⁻¹`),
returning to negative stability on the phosphorus-limited branch at
$K = 1.00\text{–}1.75$ while grazer biomass falls monotonically, and
finally crossing into boundary stability ($y^* = 0$, grazer extinction)
by $K = 2.00$.

### Bifurcation diagram and representative trajectories

``` julia
K_dense = collect(0.25:0.025:2.0)
x_min_v = Float64[]; x_max_v = Float64[]
y_min_v = Float64[]; y_max_v = Float64[]
q_mean_v = Float64[]

for Kv in K_dense
    sim = simulate_loladze(LoladzeModel(; K=Kv); tspan=(0.0, 500.0), dt=0.05)
    tail = div(3 * length(sim.times), 5):length(sim.times)
    push!(x_min_v, minimum(view(sim.producer, tail)))
    push!(x_max_v, maximum(view(sim.producer, tail)))
    push!(y_min_v, minimum(view(sim.grazer, tail)))
    push!(y_max_v, maximum(view(sim.grazer, tail)))
    push!(q_mean_v, mean(view(sim.quota, tail)))
end

plt_bif = Plots.plot(layout=(1, 2), size=(760, 350))
Plots.plot!(plt_bif[1], K_dense, y_max_v; label="Grazer max y", color=:steelblue)
Plots.plot!(plt_bif[1], K_dense, y_min_v; label="Grazer min y", color=:steelblue,
            linestyle=:dash)
Plots.plot!(plt_bif[1], K_dense, x_max_v; label="Algae max x", color=:forestgreen)
Plots.plot!(plt_bif[1], K_dense, x_min_v; label="Algae min x", color=:forestgreen,
            linestyle=:dash)
Plots.plot!(plt_bif[1]; xlabel="Light carrying capacity K (mg C L^-1)",
            ylabel="Biomass (mg C L^-1)", title="LKE (2000) Light-Enrichment Bifurcation",
            legend=:topleft)

# Four representative trajectories in (x, y) phase space
for (Kv, col, lbl) in ((0.40, :forestgreen, "K = 0.40 (C-limited eq.)"),
                       (0.60, :darkorange, "K = 0.60 (Hopf cycle)"),
                       (1.25, :steelblue, "K = 1.25 (P-limited eq.)"),
                       (2.00, :crimson, "K = 2.00 (Extinction)"))
    s = simulate_loladze(LoladzeModel(; K=Kv); tspan=(0.0, 400.0), dt=0.05)
    Plots.plot!(plt_bif[2], s.producer, s.grazer; color=col, label=lbl)
end
Plots.plot!(plt_bif[2]; xlabel="Algae x (mg C L^-1)", ylabel="Daphnia y (mg C L^-1)",
            title="Phase-Plane Regimes", legend=:topright)
png_figure(plt_bif)
```

![](02_ecology_loladze2000_stoichiometry_npzd_files/figure-commonmark/cell-3-output-1.png)

## Part 2: Closed vs. open biogeochemical NPZD cycling

In a closed biogeochemical NPZD system (`external_input = 0`,
`sinking_loss = 0`), every internal flux transfers nitrogen strictly
between compartments, so the $4 \times 6$ reaction stoichiometry matrix
$S$ satisfies the exact cokernel conservation law
$\mathbf{1}^\top S = \mathbf{0}^\top$. Because 4th-order Runge–Kutta
preserves every linear invariant, `simulate_npzd` maintains
$N(t) + P(t) + Z(t) + D(t) = M_{\mathrm{total}}$ to machine precision
(`< 1e-13`). Opening the basin to external nutrient loading and detrital
sinking shifts the system to a new steady state verifiable with
`ResilienceCore.linearise`.

``` julia
npzd_closed = NPZDModel(; m_z_quad=0.05, external_input=0.0, sinking_loss=0.0)
npzd_open = NPZDModel(; m_z_quad=0.25, external_input=0.08, sinking_loss=0.08)

S = npzd_stoichiometry_matrix(npzd_closed)
coker_err = maximum(abs, ones(1, 4) * S)

sim_cl = simulate_npzd(npzd_closed; tspan=(0.0, 150.0), dt=0.05)
sim_op = simulate_npzd(npzd_open; tspan=(0.0, 150.0), dt=0.05)
op_open = ResilienceCore.linearise(npzd_open)

md_table(["System", "Cokernel error", "Initial mass", "Final mass",
          "Max mass drift", "Open-system resilience"],
         [["Closed NPZD (I = 0, L_D = 0)", coker_err, sim_cl.total_mass[1],
           sim_cl.total_mass[end], sim_cl.max_mass_drift, "-"],
          ["Open NPZD (I = 0.08, L_D = 0.08)", coker_err, sim_op.total_mass[1],
           sim_op.total_mass[end], sim_op.max_mass_drift,
           ResilienceCore.resilience(op_open)]];
         digits=5)
```

| System | Cokernel error | Initial mass | Final mass | Max mass drift | Open-system resilience |
|:---|---:|---:|---:|---:|---:|
| Closed NPZD (I = 0, L_D = 0) | 0 | 3 | 3 | 0 | \- |
| Open NPZD (I = 0.08, L_D = 0.08) | 0 | 3 | 2.48264 | 0.51736 | 0.04475 |

``` julia
plt_npzd = Plots.plot(layout=(1, 2), size=(760, 340))
for (vec, lbl, col) in ((sim_cl.N, "N (Nutrient)", :royalblue),
                        (sim_cl.P, "P (Phyto)", :forestgreen),
                        (sim_cl.Z, "Z (Zoo)", :darkorange),
                        (sim_cl.D, "D (Detritus)", :saddlebrown))
    Plots.plot!(plt_npzd[1], sim_cl.times, vec; label=lbl, color=col)
end
Plots.plot!(plt_npzd[1], sim_cl.times, sim_cl.total_mass; label="Total M", color=:black,
            linestyle=:dash)
Plots.plot!(plt_npzd[1]; title="Closed NPZD (Exact Mass Conservation)", xlabel="Days",
            ylabel="Concentration (mmol N m^-3)", legend=:right)

for (vec, lbl, col) in ((sim_op.N, "N", :royalblue), (sim_op.P, "P", :forestgreen),
                        (sim_op.Z, "Z", :darkorange), (sim_op.D, "D", :saddlebrown))
    Plots.plot!(plt_npzd[2], sim_op.times, vec; label=lbl, color=col)
end
Plots.plot!(plt_npzd[2], sim_op.times, sim_op.total_mass; label="Total M", color=:black,
            linestyle=:dash)
Plots.plot!(plt_npzd[2]; title="Open NPZD (Loading & Sinking)", xlabel="Days",
            legend=:right)
png_figure(plt_npzd)
```

![](02_ecology_loladze2000_stoichiometry_npzd_files/figure-commonmark/cell-5-output-1.png)

## References

- Edwards, A. M. (2001). Adding detritus to a
  nutrient–phytoplankton–zooplankton model: a dynamical-systems
  approach. *Journal of Plankton Research*, 23, 389–413.
- Fasham, M. J. R., Ducklow, H. W. & McKelvie, S. M. (1990). A
  nitrogen-based model of plankton dynamics in the oceanic mixed layer.
  *Journal of Marine Research*, 48, 591–639.
- Loladze, I., Kuang, Y. & Elser, J. J. (2000). Stoichiometry in
  producer–grazer systems: linking energy flow with element cycling.
  *Bulletin of Mathematical Biology*, 62, 1137–1162.
- Sterner, R. W. & Elser, J. J. (2002). *Ecological Stoichiometry: The
  Biology of Elements from Molecules to the Biosphere*. Princeton
  University Press.
