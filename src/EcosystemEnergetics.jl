"""
    EcosystemEnergetics

Mass-balance food-web modelling, Ecological Network Analysis, dynamic foraging-arena
ecosystem simulation, ecological stoichiometry, bioenergetics, toxicokinetic–toxicodynamic
survival modelling, and natural-capital accounting in Julia 1.13:

- **Ecopath mass-balance food webs** (Christensen & Pauly 1992; Pauly et al. 2000):
  exact linear solver [`balance_ecopath`](@ref) and solver-agnostic `JuMP` L1 minimal
  adjustment rebalancer [`rebalance_ecopath_program`](@ref) / [`rebalance_ecopath`](@ref).
- **Ecological Network Analysis (ENA)** (Ulanowicz 1986, 2004; Finn 1976; Ulanowicz &
  Puccia 1990): [`FlowNetwork`](@ref), [`trophic_levels`](@ref), [`lindeman_spine`](@ref),
  [`ena_metrics`](@ref), and [`mixed_trophic_impact`](@ref).
- **Ecosim foraging-arena dynamics** (Walters et al. 1997, 2000): [`EcosimModel`](@ref),
  AD-safe [`ecosim_rhs`](@ref), and built-in RK4 integrator [`simulate_ecosim`](@ref).
- **Closed biogeochemical NPZD & C:N:P stoichiometry** (Sterner & Elser 2002; Loladze,
  Kuang & Elser 2000): [`NPZDModel`](@ref), [`simulate_npzd`](@ref),
  [`LoladzeModel`](@ref), [`loladze_equilibrium`](@ref), and [`simulate_loladze`](@ref).
- **Bioenergetics & ecotoxicology** (Kooijman 2010; Jager et al. 2011):
  [`StandardDEB`](@ref), [`simulate_deb`](@ref), [`GUTSModel`](@ref),
  [`simulate_guts`](@ref), and [`guts_lc50`](@ref).
- **Natural capital accounting & declining social discounting** (Weitzman 1998; Arrow et
  al. 2013): [`constant_discount`](@ref), [`hyperbolic_discount`](@ref),
  [`ramsey_discount`](@ref), [`weitzman_discount`](@ref), [`EcosystemServiceAccount`](@ref),
  and [`natural_capital_npv`](@ref).
- **Peatland ecohydrology & GHG carbon balance** (Clymo 1984; Evans et al. 2021):
  [`PeatlandWaterTableModel`](@ref), [`PeatlandCarbonResult`](@ref),
  [`peatland_carbon_balance`](@ref), [`peatland_to_flow_network`](@ref), and
  [`peatland_service_account`](@ref).

Optional weak-dependency extensions connect to `ResilienceCore`, `DecisionAnalysis`,
`AdaptiveManagement`, and `SciMLBase`.
"""
module EcosystemEnergetics

import EcologicalInterfaces: with_parameters, apply_action, simulate, outcome,
                             parameter_draws, draw_weights, AbstractEcologicalAction,
                             NoIntervention, no_intervention, species_trajectory,
                             final_abundance
using ForwardDiff: ForwardDiff
using JuMP: JuMP
using LinearAlgebra: I, dot, eigvals, inv, issuccess, lu, norm
using Logging: @warn
using Random: AbstractRNG, Xoshiro
using Statistics: mean
using Tables: Tables

# Exceptions
export EnergeticsError, MassBalanceError, StoichiometryError, ThermodynamicError,
       MissingEnergeticsExtensionError

# Re-exported EcologicalInterfaces adapter verbs & traits
export with_parameters, apply_action, simulate, outcome, parameter_draws, draw_weights,
       AbstractEcologicalAction, NoIntervention, no_intervention, species_trajectory,
       final_abundance

# Ecopath mass-balance & JuMP L1 rebalancer
export EcopathGroup, EcopathModel, EcopathBalance, EcopathRebalanceProgram,
       EcopathRebalanceResult, n_groups, n_fleets, group_names, balance_ecopath,
       rebalance_ecopath_program, rebalance_ecopath

# Ecological Network Analysis (ENA)
export FlowNetwork, TrophicSummary, LindemanSpine, ENAMetrics, MixedTrophicImpact,
       n_compartments, flow_balance_residuals, is_balanced, trophic_levels,
       lindeman_spine, ena_metrics, mixed_trophic_impact

# Ecosim foraging-arena simulation
export EcosimModel, EcosimSimulation, ecosim_rhs, simulate_ecosim

# Biogeochemical NPZD & Loladze-Kuang-Elser stoichiometry
export NPZDModel, NPZDSimulation, npzd_stoichiometry_matrix, npzd_rhs, simulate_npzd,
       LoladzeModel, LoladzeSimulation, loladze_quota, loladze_rhs, loladze_equilibria,
       loladze_equilibrium, simulate_loladze

# Standard DEB & GUTS-RED TKTD
export StandardDEB, DEBSimulation, deb_compound_parameters, deb_fluxes, deb_rhs,
       simulate_deb, GUTSModel, GUTSSimulation, guts_rhs, guts_survival_analytical,
       simulate_guts, guts_lc50

# Natural capital accounting & declining discounting
export WeitzmanDiscount, AbstractDiscountSchedule, ConstantDiscountSchedule,
       HyperbolicDiscountSchedule, RamseyDiscountSchedule, WeitzmanSchedule,
       constant_discount, hyperbolic_discount, ramsey_rate, ramsey_discount,
       weitzman_discount, EcosystemServiceFlow, EcosystemServiceAccount,
       NaturalCapitalValuation, natural_capital_npv

# Peatland ecohydrology & GHG carbon balance
export PeatlandWaterTableModel, PeatlandCarbonResult, peatland_carbon_balance,
       peatland_to_flow_network, peatland_service_account

# Adapter actions & weak-dependency extension entry points
export FleetEffortAction, EnergeticsParameterAction,
       ecosim_decision_problem, natural_capital_decision_problem,
       ecosim_operating_model, to_ode_problem

include("errors.jl")
include("ecopath.jl")
include("ena.jl")
include("ecosim.jl")
include("stoichiometry.jl")
include("deb_tktd.jl")
include("natural_capital.jl")
include("peatland.jl")
include("interfaces.jl")

end # module EcosystemEnergetics
