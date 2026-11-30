# Standard DEB, GUTS-RED Ecotoxicology, and Natural Capital

## Standard Dynamic Energy Budget (Kooijman 2010)

```@docs
StandardDEB
DEBSimulation
deb_compound_parameters
deb_fluxes
deb_rhs
simulate_deb
```

## Reduced GUTS TKTD Survival Models (Jager et al. 2011)

```@docs
GUTSModel
GUTSSimulation
guts_rhs
guts_survival_analytical
simulate_guts
guts_lc50
```

## Natural Capital Accounting and Declining Discounting

```@docs
WeitzmanDiscount
AbstractDiscountSchedule
ConstantDiscountSchedule
HyperbolicDiscountSchedule
RamseyDiscountSchedule
WeitzmanSchedule
constant_discount
hyperbolic_discount
ramsey_rate
ramsey_discount
weitzman_discount
EcosystemServiceFlow
EcosystemServiceAccount
NaturalCapitalValuation
natural_capital_npv
```
