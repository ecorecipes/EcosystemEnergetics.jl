# EcosystemEnergetics.jl

Mass-balance food-web modelling, Ecological Network Analysis, dynamic foraging-arena
ecosystem simulation, ecological stoichiometry, Standard DEB bioenergetics, GUTS-RED
ecotoxicology, and natural-capital accounting with declining social discounting in Julia
1.13.

## Features

- **Ecopath mass-balance food webs** (Christensen & Pauly 1992; Pauly et al. 2000): exact
  linear mass-balance solver (`balance_ecopath`) for arbitrary combinations of missing
  biomasses $B_i$ and ecotrophic efficiencies $EE_i$, thermodynamic validation, and
  solver-agnostic `JuMP` L1 minimal-adjustment rebalancing (`rebalance_ecopath_program`,
  `rebalance_ecopath`).
- **Ecological Network Analysis (ENA)** (Ulanowicz 1986, 2004; Finn 1976; Ulanowicz &
  Puccia 1990): `FlowNetwork`, fractional Lindeman `trophic_levels` and omnivory indices,
  canonical `lindeman_spine` trophic aggregation, `ena_metrics` (TST, $T_{\cdot\cdot}$,
  Finn Cycling Index, APL, AMI, Ascendency, Development Capacity, Overhead), and
  `mixed_trophic_impact`.
- **Ecosim foraging-arena simulation** (Walters et al. 1997, 2000): `EcosimModel` with
  exact zero-drift baseline equilibrium (`< 1e-13`), `ForwardDiff`-compatible `ecosim_rhs`,
  and built-in RK4 integration (`simulate_ecosim`).
- **Closed biogeochemical NPZD & ecological stoichiometry** (Sterner & Elser 2002; Loladze,
  Kuang & Elser 2000): exact mass-conserving `NPZDModel` (`1ᵀ S = 0`) and `LoladzeModel`
  (`loladze_equilibria`, `loladze_equilibrium`, `simulate_loladze`) reproducing the classic
  light-enrichment Hopf bifurcation and paradox of energy enrichment.
- **Bioenergetics & ecotoxicology** (Kooijman 2010; Jager et al. 2011; EFSA 2018):
  kappa-rule `StandardDEB` (`deb_compound_parameters`, `deb_fluxes`, `simulate_deb`) and
  reduced `GUTSModel` Stochastic Death (`:sd`) / Individual Tolerance (`:it`) with
  `simulate_guts`, `guts_survival_analytical`, and exact `guts_lc50`.
- **Natural capital accounting & declining discounting** (Weitzman 1998; Arrow et al. 2013):
  `constant_discount`, `hyperbolic_discount`, `ramsey_discount`, `weitzman_discount`,
  `EcosystemServiceAccount`, and `natural_capital_npv`.
- **Ecosystem extensions (weak dependencies)**:
  - `ResilienceCore.jl`: `ResilienceCore.linearise` via `ForwardDiff.jacobian` on
    `EcosimModel`, `NPZDModel`, and `LoladzeModel`, plus `derivation_events` and
    `derivation_ledger`.
  - `DecisionAnalysis.jl`: `ecosim_decision_problem` and `natural_capital_decision_problem`.
  - `AdaptiveManagement.jl`: `ecosim_operating_model` for closed-loop ecosystem MSE.
  - `SciMLBase.jl`: `to_ode_problem` on all five dynamical models.

## Installation

`EcosystemEnergetics.jl` requires Julia 1.13 or later. Install via [EcorecipesRegistry](https://github.com/ecorecipes/EcorecipesRegistry):

```julia
using Pkg
Pkg.Registry.add(url="https://github.com/ecorecipes/EcorecipesRegistry.git")
Pkg.add("EcosystemEnergetics")
```

## Quick start

```julia
using EcosystemEnergetics

# Balance a food web and run Ecological Network Analysis
groups = [
    EcopathGroup(:phytoplankton; role=:producer, biomass=12.0, pb=90.0),
    EcopathGroup(:zooplankton; role=:consumer, biomass=5.0, pb=25.0, qb=90.0, gs=0.2),
    EcopathGroup(:forage_fish; role=:consumer, biomass=6.0, pb=2.4, qb=10.0, gs=0.2),
    EcopathGroup(:detritus; role=:detritus, biomass=40.0),
]
diet = [0.0 0 0 0; 0.88 0 0 0.12; 0.15 0.77 0 0.08; 0 0 0 0]
bal = balance_ecopath(EcopathModel(groups, diet; landings=[0.0, 0.0, 2.5, 0.0]))
ena = ena_metrics(bal)
mti = mixed_trophic_impact(bal)

# Simulate dynamic Ecosim harvest scenarios
em = EcosimModel(bal; vulnerabilities=2.0)
sim = simulate_ecosim(em; tspan=(0.0, 30.0), dt=0.05, fleet_schedule=1.5)
```

## Case studies and validation

Three rendered Quarto case studies live under `vignettes/` (`.qmd`, `.md`, `.html`, `.pdf`)
and are synced into the Documenter manual (`docs/src/tutorials/`). To run them locally,
activate the `vignettes/` environment (`julia --project=vignettes -e 'using Pkg; Pkg.instantiate()'`);
the presentation helpers (`md_table`, `labelled_table`, `png_figure`) used for formatted
output are defined in [`vignettes/_common.jl`](vignettes/_common.jl):

1. `01_ecology_ecopath_ecosim_ena`: Tilly (1968) / Ulanowicz (1986) Cone Spring ENA
   replication plus coastal marine Ecopath, JuMP L1 rebalancing, Ecosim donor vs. predator
   control, `ResilienceCore.linearise`, and `AdaptiveManagement` MSE.
2. `02_ecology_loladze2000_stoichiometry_npzd`: Loladze, Kuang & Elser (2000) algae–*Daphnia*
   light-enrichment bifurcation and closed vs. open mass-conserving NPZD cycling.
3. `03_ecology_deb_guts_natural_capital`: Kooijman (2010) Standard DEB scaling, Jager et al.
   (2011) GUTS-RED-SD vs. GUTS-RED-IT survival and $LC_{50}(t)$, and Weitzman (1998)
   declining discounting in `DecisionAnalysis.jl`.

Cross-language validation against R `NetIndices 1.4.4.1`, R `deSolve 1.42`, and Python
`numpy 2.0.2` / `scipy 1.13.1` is documented in [validation/README.md](validation/README.md).
