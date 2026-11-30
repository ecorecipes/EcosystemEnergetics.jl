# Ecopath Mass Balance and Ecological Network Analysis

## Ecopath Food-Web Specification and Solving

```@docs
EcopathGroup
EcopathModel
EcopathBalance
n_groups
n_fleets
group_names
balance_ecopath
```

## Solver-Agnostic JuMP L1 Mass Rebalancing

```@docs
EcopathRebalanceProgram
EcopathRebalanceResult
rebalance_ecopath_program
rebalance_ecopath
```

## Ecological Network Analysis (ENA)

```@docs
FlowNetwork
n_compartments
flow_balance_residuals
is_balanced
TrophicSummary
trophic_levels
LindemanSpine
lindeman_spine
ENAMetrics
ena_metrics
MixedTrophicImpact
mixed_trophic_impact
```
