# EcosystemEnergetics.jl

**`EcosystemEnergetics.jl`** is a package in the `ecorecipes` Julia 1.13
ecosystem for mass-balance food-web modelling, Ecological Network Analysis, dynamic
foraging-arena ecosystem simulation, ecological stoichiometry, bioenergetics,
toxicokinetic–toxicodynamic survival modelling, and natural-capital accounting.

## Overview

- **Ecopath mass-balance food webs** (Christensen & Pauly 1992; Pauly et al. 2000):
  [`EcopathGroup`](@ref), [`EcopathModel`](@ref), exact linear mass-balance solver
  [`balance_ecopath`](@ref), and solver-agnostic `JuMP` L1 minimal-adjustment rebalancer
  [`rebalance_ecopath_program`](@ref) / [`rebalance_ecopath`](@ref).
- **Ecological Network Analysis (ENA)** (Ulanowicz 1986, 2004; Finn 1976; Ulanowicz &
  Puccia 1990): [`FlowNetwork`](@ref), fractional [`trophic_levels`](@ref) and omnivory
  indices, canonical [`lindeman_spine`](@ref) aggregation, whole-system [`ena_metrics`](@ref)
  (TST, $T_{\cdot\cdot}$, FCI, APL, AMI, Ascendency, Development Capacity, Overhead), and
  [`mixed_trophic_impact`](@ref).
- **Ecosim foraging-arena dynamics** (Walters et al. 1997, 2000): [`EcosimModel`](@ref)
  calibrated directly from [`EcopathBalance`](@ref) with exact zero-drift baseline
  equilibrium, `ForwardDiff`-compatible [`ecosim_rhs`](@ref), and built-in RK4 integrator
  [`simulate_ecosim`](@ref).
- **Biogeochemical NPZD and C:N:P stoichiometry** (Sterner & Elser 2002; Loladze, Kuang &
  Elser 2000): closed mass-conserving [`NPZDModel`](@ref) / [`simulate_npzd`](@ref) and
  [`LoladzeModel`](@ref) / [`loladze_equilibria`](@ref) / [`simulate_loladze`](@ref).
- **Standard DEB and GUTS-RED TKTD** (Kooijman 2010; Jager et al. 2011; EFSA 2018):
  kappa-rule [`StandardDEB`](@ref) / [`simulate_deb`](@ref) and reduced GUTS Stochastic
  Death (`:sd`) / Individual Tolerance (`:it`) [`GUTSModel`](@ref) / [`simulate_guts`](@ref)
  / [`guts_lc50`](@ref).
- **Natural capital accounting and declining social discounting** (Weitzman 1998; Arrow et
  al. 2013): [`constant_discount`](@ref), [`hyperbolic_discount`](@ref),
  [`ramsey_discount`](@ref), [`weitzman_discount`](@ref), [`EcosystemServiceAccount`](@ref),
  and [`natural_capital_npv`](@ref).
- **Peatland ecohydrology and GHG carbon balance** (Clymo 1984; Evans et al. 2021):
  [`PeatlandWaterTableModel`](@ref), [`PeatlandCarbonResult`](@ref),
  [`peatland_carbon_balance`](@ref), [`peatland_to_flow_network`](@ref), and
  [`peatland_service_account`](@ref).

## Architecture and ecosystem integration

`EcosystemEnergetics.jl` is solver-agnostic—users bring their preferred JuMP-compatible LP
optimizer for [`rebalance_ecopath`](@ref) and ODE solver via `SciMLBase` when needed—and
provides optional weak-dependency extensions integrating seamlessly with:

- `ResilienceCore.jl` (`ResilienceCore.linearise` via `ForwardDiff.jacobian` or optional
  central finite differences `fd_eps` on [`EcosimModel`](@ref) — including `living_only`
  and `fishing_effort` options — [`NPZDModel`](@ref), and [`LoladzeModel`](@ref), plus
  `derivation_events` / `derivation_ledger`).
- `DecisionAnalysis.jl` ([`ecosim_decision_problem`](@ref) and
  [`natural_capital_decision_problem`](@ref)).
- `AdaptiveManagement.jl` ([`ecosim_operating_model`](@ref) for closed-loop ecosystem MSE).
- `SciMLBase.jl` ([`to_ode_problem`](@ref) for all five dynamical models).

```@docs
EcosystemEnergetics
```
