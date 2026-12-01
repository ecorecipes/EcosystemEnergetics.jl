# Peatland ecohydrology, greenhouse-gas carbon balance, ENA network mapping, and
# natural-capital restoration accounting:
#   - Evans et al. (2021, Nature 593:548-552) empirical water-table depth (WTD)
#     relationships for peatland CO2 and CH4 fluxes and the intermediate rewetting optimum.
#   - Clymo (1984, Phil. Trans. R. Soc. Lond. B 303:605-654) two-layer acrotelm-catotelm
#     peat accumulation and asymptotic carbon store.

const _CO2_TO_C = 12.0 / 44.0 # stoichiometric mass fraction of C in CO2
const _CH4_TO_C = 12.0 / 16.0 # stoichiometric mass fraction of C in CH4

"""
    PeatlandWaterTableModel(; co2_slope_t_per_ha_yr_per_cm = 0.27,
                              co2_intercept_t_per_ha_yr = -4.5,
                              ch4_max_kg_per_ha_yr = 180.0,
                              ch4_decay_per_cm = 0.08,
                              doc_export_tC_per_ha_yr = 0.25,
                              acrotelm_npp_tC_per_ha_yr = 2.5,
                              acrotelm_decay_yr = 0.05,
                              catotelm_decay_yr = 1e-4,
                              acrotelm_depth_m = 0.25,
                              bulk_density_kg_m3 = 100.0,
                              carbon_fraction = 0.5,
                              gwp100_ch4 = 27.2)

Immutable ecohydrological peatland greenhouse-gas and carbon-accumulation model coupling
**Evans et al. (2021)** empirical water-table depth (WTD) ``\\mathrm{CO}_2``/``\\mathrm{CH}_4``
flux relationships with **Clymo (1984)** two-layer acrotelm–catotelm peat accumulation.

Water-table depth `wtd_cm` is measured in centimetres below the peat surface (`0` =
surface-flooded anoxic peat, positive = deeper drained water table; inundated values
`wtd_cm < 0` are clamped to `wtd_eff = max(wtd_cm, 0.0)`):

```math
\\begin{aligned}
F_{\\mathrm{CO}_2}(\\mathrm{WTD}) &= a_{\\mathrm{CO}_2} + b_{\\mathrm{CO}_2}\\,\\mathrm{WTD}_{\\mathrm{eff}}
\\quad (\\mathrm{t\\,CO_2\\,ha^{-1}\\,yr^{-1}}), \\\\
F_{\\mathrm{CH}_4}(\\mathrm{WTD}) &= F_{\\mathrm{CH}_4,\\max}\\,e^{-\\lambda_{\\mathrm{CH}_4}\\,\\mathrm{WTD}_{\\mathrm{eff}}}
\\quad (\\mathrm{kg\\,CH_4\\,ha^{-1}\\,yr^{-1}}), \\\\
F_{\\mathrm{GHG}}(\\mathrm{WTD}) &= F_{\\mathrm{CO}_2} + 10^{-3}\\,\\mathrm{GWP}_{100}\\,F_{\\mathrm{CH}_4}
\\quad (\\mathrm{t\\,CO_2e\\,ha^{-1}\\,yr^{-1}}).
\\end{aligned}
```

Positive atmospheric fluxes denote net emissions to the atmosphere and negative values
denote net uptake. Under **Clymo (1984)**, the effective oxic acrotelm depth
``h_{\\mathrm{eff}} = \\max(h_a, \\mathrm{WTD}_{\\mathrm{eff}} / 100)`` gives acrotelm
carbon mass ``M_a = 10\\,\\rho\\,f_C\\,h_{\\mathrm{eff}}`` (`t C ha⁻¹`), residence time
``\\tau_a = M_a / p_a`` (`yr`), catotelm carbon input
``p_c = p_a e^{-\\alpha_a \\tau_a}`` (`t C ha⁻¹ yr⁻¹`), and asymptotic peat carbon store
``M_\\infty = p_c / \\alpha_c`` (`t C ha⁻¹`).

# Fields
- `co2_slope_t_per_ha_yr_per_cm::Float64`: linear ``\\mathrm{CO}_2`` emission increase per cm
  WTD drawdown (`t CO₂ ha⁻¹ yr⁻¹ cm⁻¹`, `>= 0`; default `0.27`, Evans et al. 2021).
- `co2_intercept_t_per_ha_yr::Float64`: net ``\\mathrm{CO}_2`` flux at `wtd_cm = 0`
  (`t CO₂ ha⁻¹ yr⁻¹`; default `-4.5`, net uptake at shallow WTD).
- `ch4_max_kg_per_ha_yr::Float64`: flooded-surface ``\\mathrm{CH}_4`` flux at `wtd_cm = 0`
  (`kg CH₄ ha⁻¹ yr⁻¹`, `>= 0`; default `180.0`).
- `ch4_decay_per_cm::Float64`: exponential ``\\mathrm{CH}_4`` attenuation rate with WTD
  (`cm⁻¹`, `>= 0`; default `0.08`).
- `doc_export_tC_per_ha_yr::Float64`: lateral dissolved organic carbon export
  (`t C ha⁻¹ yr⁻¹`, `>= 0`; default `0.25`).
- `acrotelm_npp_tC_per_ha_yr::Float64`: surface vegetation / Sphagnum net primary
  production entering the acrotelm `p_a` (`t C ha⁻¹ yr⁻¹`, `> 0`; default `2.5`).
- `acrotelm_decay_yr::Float64`: oxic acrotelm first-order decay rate `α_a` (`yr⁻¹`, `>= 0`;
  default `0.05`).
- `catotelm_decay_yr::Float64`: anoxic catotelm first-order decay rate `α_c` (`yr⁻¹`, `> 0`;
  default `1e-4`).
- `acrotelm_depth_m::Float64`: baseline natural acrotelm thickness `h_a` (`m`, `>= 0`;
  default `0.25`).
- `bulk_density_kg_m3::Float64`: dry peat bulk density `ρ` (`kg m⁻³`, `> 0`; default `100.0`).
- `carbon_fraction::Float64`: peat dry-mass carbon fraction `f_C ∈ (0, 1]` (default `0.5`).
- `gwp100_ch4::Float64`: 100-year Global Warming Potential of non-fossil ``\\mathrm{CH}_4``
  (`t CO₂e / t CH₄`, `> 0`; default `27.2`, IPCC AR6).
"""
struct PeatlandWaterTableModel
    co2_slope_t_per_ha_yr_per_cm::Float64
    co2_intercept_t_per_ha_yr::Float64
    ch4_max_kg_per_ha_yr::Float64
    ch4_decay_per_cm::Float64
    doc_export_tC_per_ha_yr::Float64
    acrotelm_npp_tC_per_ha_yr::Float64
    acrotelm_decay_yr::Float64
    catotelm_decay_yr::Float64
    acrotelm_depth_m::Float64
    bulk_density_kg_m3::Float64
    carbon_fraction::Float64
    gwp100_ch4::Float64

    function PeatlandWaterTableModel(;
                                     co2_slope_t_per_ha_yr_per_cm::Real=0.27,
                                     co2_intercept_t_per_ha_yr::Real=-4.5,
                                     ch4_max_kg_per_ha_yr::Real=180.0,
                                     ch4_decay_per_cm::Real=0.08,
                                     doc_export_tC_per_ha_yr::Real=0.25,
                                     acrotelm_npp_tC_per_ha_yr::Real=2.5,
                                     acrotelm_decay_yr::Real=0.05,
                                     catotelm_decay_yr::Real=1e-4,
                                     acrotelm_depth_m::Real=0.25,
                                     bulk_density_kg_m3::Real=100.0,
                                     carbon_fraction::Real=0.5,
                                     gwp100_ch4::Real=27.2)
        slope = Float64(co2_slope_t_per_ha_yr_per_cm)
        inter = Float64(co2_intercept_t_per_ha_yr)
        ch4_m = Float64(ch4_max_kg_per_ha_yr)
        ch4_d = Float64(ch4_decay_per_cm)
        doc = Float64(doc_export_tC_per_ha_yr)
        npp = Float64(acrotelm_npp_tC_per_ha_yr)
        a_dec = Float64(acrotelm_decay_yr)
        c_dec = Float64(catotelm_decay_yr)
        a_dep = Float64(acrotelm_depth_m)
        rho = Float64(bulk_density_kg_m3)
        cf = Float64(carbon_fraction)
        gwp = Float64(gwp100_ch4)

        all(isfinite,
            (slope, inter, ch4_m, ch4_d, doc, npp, a_dec, c_dec, a_dep, rho, cf, gwp)) ||
            throw(ArgumentError("all PeatlandWaterTableModel parameters must be finite"))
        slope >= 0.0 ||
            throw(ArgumentError("co2_slope_t_per_ha_yr_per_cm must be >= 0, got $co2_slope_t_per_ha_yr_per_cm"))
        ch4_m >= 0.0 ||
            throw(ArgumentError("ch4_max_kg_per_ha_yr must be >= 0, got $ch4_max_kg_per_ha_yr"))
        ch4_d >= 0.0 ||
            throw(ArgumentError("ch4_decay_per_cm must be >= 0, got $ch4_decay_per_cm"))
        doc >= 0.0 ||
            throw(ArgumentError("doc_export_tC_per_ha_yr must be >= 0, got $doc_export_tC_per_ha_yr"))
        npp > 0.0 ||
            throw(ArgumentError("acrotelm_npp_tC_per_ha_yr must be > 0, got $acrotelm_npp_tC_per_ha_yr"))
        a_dec >= 0.0 ||
            throw(ArgumentError("acrotelm_decay_yr must be >= 0, got $acrotelm_decay_yr"))
        c_dec > 0.0 ||
            throw(ArgumentError("catotelm_decay_yr must be > 0, got $catotelm_decay_yr"))
        a_dep >= 0.0 ||
            throw(ArgumentError("acrotelm_depth_m must be >= 0, got $acrotelm_depth_m"))
        rho > 0.0 ||
            throw(ArgumentError("bulk_density_kg_m3 must be > 0, got $bulk_density_kg_m3"))
        (0.0 < cf <= 1.0) ||
            throw(ArgumentError("carbon_fraction must lie in (0, 1], got $carbon_fraction"))
        gwp > 0.0 || throw(ArgumentError("gwp100_ch4 must be > 0, got $gwp100_ch4"))

        return new(slope, inter, ch4_m, ch4_d, doc, npp, a_dec, c_dec, a_dep, rho, cf, gwp)
    end
end

"""
    PeatlandCarbonResult

Immutable peatland greenhouse-gas and Clymo (1984) carbon-balance evaluation returned by
[`peatland_carbon_balance`](@ref).

# Fields
- `wtd_cm::Float64`: evaluated water-table depth below peat surface (`cm`).
- `co2_flux_tCO2_ha_yr::Float64`: net ``\\mathrm{CO}_2`` flux (`t CO₂ ha⁻¹ yr⁻¹`; positive =
  emission to atmosphere, negative = net uptake).
- `ch4_flux_kgCH4_ha_yr::Float64`: methane emission flux (`kg CH₄ ha⁻¹ yr⁻¹`, `>= 0`).
- `ch4_co2e_tCO2e_ha_yr::Float64`: ``\\mathrm{CO}_2``-equivalent methane warming flux
  `1e-3 * ch4_flux_kgCH4_ha_yr * gwp100_ch4` (`t CO₂e ha⁻¹ yr⁻¹`).
- `net_ghg_tCO2e_ha_yr::Float64`: net radiative GHG flux
  `co2_flux_tCO2_ha_yr + ch4_co2e_tCO2e_ha_yr` (`t CO₂e ha⁻¹ yr⁻¹`).
- `doc_export_tC_ha_yr::Float64`: lateral dissolved organic carbon export
  (`t C ha⁻¹ yr⁻¹`).
- `net_carbon_balance_tC_ha_yr::Float64`: Net Ecosystem Carbon Balance
  `-(12/44) * co2_flux - (12/16) * (ch4_flux / 1000) - doc_export` (`t C ha⁻¹ yr⁻¹`;
  positive = net carbon accumulation in peat).
- `clymo_catotelm_input_tC_ha_yr::Float64`: Clymo (1984) carbon transfer rate entering the
  anoxic catotelm `p_c = p_a * exp(-α_a * τ_a)` (`t C ha⁻¹ yr⁻¹`).
- `clymo_asymptotic_mass_tC_ha::Float64`: Clymo (1984) asymptotic steady-state peat carbon
  store `M_∞ = p_c / α_c` (`t C ha⁻¹`).
"""
struct PeatlandCarbonResult
    wtd_cm::Float64
    co2_flux_tCO2_ha_yr::Float64
    ch4_flux_kgCH4_ha_yr::Float64
    ch4_co2e_tCO2e_ha_yr::Float64
    net_ghg_tCO2e_ha_yr::Float64
    doc_export_tC_ha_yr::Float64
    net_carbon_balance_tC_ha_yr::Float64
    clymo_catotelm_input_tC_ha_yr::Float64
    clymo_asymptotic_mass_tC_ha::Float64
end

"""
    peatland_carbon_balance(model::PeatlandWaterTableModel, wtd_cm::Real) -> PeatlandCarbonResult
    peatland_carbon_balance(model::PeatlandWaterTableModel, wtd_cm::AbstractVector{<:Real}) -> Vector{PeatlandCarbonResult}

Evaluate peatland ``\\mathrm{CO}_2`` and ``\\mathrm{CH}_4`` fluxes (Evans et al. 2021),
net ``\\mathrm{CO}_2``-equivalent GHG forcing, Net Ecosystem Carbon Balance (NECB), and
**Clymo (1984)** catotelm carbon input and asymptotic peat carbon store at water-table
depth(s) `wtd_cm` (`cm` below surface; `0` = flooded, positive = drained).
"""
function peatland_carbon_balance(model::PeatlandWaterTableModel, wtd_cm::Real)
    wtd = Float64(wtd_cm)
    isfinite(wtd) || throw(ArgumentError("wtd_cm must be finite, got $wtd_cm"))
    wtd_eff = max(wtd, 0.0)

    co2_flux = model.co2_intercept_t_per_ha_yr +
               model.co2_slope_t_per_ha_yr_per_cm * wtd_eff
    ch4_flux = model.ch4_max_kg_per_ha_yr * exp(-model.ch4_decay_per_cm * wtd_eff)
    ch4_co2e = (ch4_flux * 1e-3) * model.gwp100_ch4
    net_ghg = co2_flux + ch4_co2e
    doc_export = model.doc_export_tC_per_ha_yr

    co2_C = co2_flux * _CO2_TO_C
    ch4_C = (ch4_flux * 1e-3) * _CH4_TO_C
    necb = -co2_C - ch4_C - doc_export

    # Clymo (1984) acrotelm-catotelm accumulation:
    # Effective aerated acrotelm depth h_eff = max(acrotelm_depth_m, wtd_eff / 100)
    # Acrotelm carbon stock M_a = 10 * bulk_density * carbon_fraction * h_eff (t C / ha)
    h_eff = max(model.acrotelm_depth_m, wtd_eff * 0.01)
    acrotelm_mass_tC_ha = 10.0 * model.bulk_density_kg_m3 * model.carbon_fraction * h_eff
    tau_a = acrotelm_mass_tC_ha / model.acrotelm_npp_tC_per_ha_yr
    p_c = model.acrotelm_npp_tC_per_ha_yr * exp(-model.acrotelm_decay_yr * tau_a)
    m_asymp = p_c / model.catotelm_decay_yr

    return PeatlandCarbonResult(wtd, co2_flux, ch4_flux, ch4_co2e, net_ghg, doc_export,
                                necb, p_c, m_asymp)
end

function peatland_carbon_balance(model::PeatlandWaterTableModel,
                                 wtd_cm::AbstractVector{<:Real})
    return PeatlandCarbonResult[peatland_carbon_balance(model, w) for w in wtd_cm]
end

"""
    peatland_to_flow_network(model::PeatlandWaterTableModel, wtd_cm::Real) -> FlowNetwork

Map a peatland carbon cycle evaluated at water-table depth `wtd_cm` (`cm`) into a
mass-balanced three-compartment [`FlowNetwork`](@ref) ready for [`ena_metrics`](@ref),
[`trophic_levels`](@ref), [`lindeman_spine`](@ref), and [`mixed_trophic_impact`](@ref):

1. `:vegetation` (`living = true`): assimilates net primary production (`inputs[1]`) and
   transfers litterfall to `:acrotelm`.
2. `:acrotelm` (`living = false`): receives litterfall, transfers Clymo (1984) catotelm
   input `p_c` to `:catotelm`, exports lateral DOC (plus contemporary surface carbon
   storage when net accumulation exceeds `p_c`), and releases aerobic ``\\mathrm{CO}_2``
   respiration.
3. `:catotelm` (`living = false`): receives `p_c` from `:acrotelm`, releases anoxic
   ``\\mathrm{CH}_4`` (and drained peat oxidation ``\\mathrm{CO}_2`` when total ecosystem
   respiration exceeds acrotelm turnover), and records long-term net carbon burial as
   usable export (or legacy peat stock oxidation as boundary import when drained).

All compartments satisfy exact steady-state flow balance (`is_balanced(net) == true`) in
carbon units (`t C ha⁻¹ yr⁻¹`).
"""
function peatland_to_flow_network(model::PeatlandWaterTableModel, wtd_cm::Real)
    res = peatland_carbon_balance(model, wtd_cm)
    p_a = model.acrotelm_npp_tC_per_ha_yr
    doc = res.doc_export_tC_ha_yr
    co2_C = res.co2_flux_tCO2_ha_yr * _CO2_TO_C
    ch4_C = (res.ch4_flux_kgCH4_ha_yr * 1e-3) * _CH4_TO_C

    # Ensure nonnegative gross heterotrophic CO2 respiration even under custom extreme parameters
    npp_eff = max(p_a, -co2_C)
    r_co2_tot = max(0.0, npp_eff + co2_C)
    p_c = min(res.clymo_catotelm_input_tC_ha_yr, npp_eff)

    flows = zeros(Float64, 3, 3)
    inputs = zeros(Float64, 3)
    exports = zeros(Float64, 3)
    respirations = zeros(Float64, 3)

    # 1. Vegetation -> Acrotelm
    inputs[1] = npp_eff
    flows[1, 2] = npp_eff

    # 2. Acrotelm -> Catotelm + DOC export + aerobic CO2 respiration (+ contemporary accumulation)
    flows[2, 3] = p_c
    rem_acro = npp_eff - p_c - doc
    if rem_acro >= 0.0
        r_acro = min(r_co2_tot, rem_acro)
        r_cat_co2 = r_co2_tot - r_acro
        exports[2] = doc + (rem_acro - r_acro)
        respirations[2] = r_acro
    else
        r_cat_co2 = r_co2_tot
        inputs[2] = -rem_acro
        exports[2] = doc
        respirations[2] = 0.0
    end

    # 3. Catotelm: anoxic CH4 + any legacy peat CO2 oxidation + net burial / stock drawdown
    r_cat = ch4_C + r_cat_co2
    respirations[3] = r_cat
    net_cat = p_c - r_cat
    if net_cat >= 0.0
        exports[3] = net_cat
    else
        inputs[3] = -net_cat
    end

    return FlowNetwork(flows, inputs, exports, respirations;
                       names=[:vegetation, :acrotelm, :catotelm],
                       living=[true, false, false])
end

"""
    peatland_service_account(model::PeatlandWaterTableModel,
                             wtd_schedule_cm::AbstractVector{<:Real};
                             area_ha = 1.0, carbon_price = 80.0,
                             baseline_wtd_cm = 40.0,
                             service_name = :peatland_ghg_avoidance,
                             times = nothing,
                             account_name = :peatland_restoration,
                             unit = "currency/yr") -> EcosystemServiceAccount

Construct a regulating [`EcosystemServiceAccount`](@ref) valuing annual avoided peatland
greenhouse-gas emissions under water-table management schedule `wtd_schedule_cm` relative
to a business-as-usual drained baseline `baseline_wtd_cm` (`cm`), ready to pass directly
into [`natural_capital_npv`](@ref):

```math
v_k = \\bigl(F_{\\mathrm{GHG}}(\\mathrm{WTD}_{\\mathrm{base}}) -
      F_{\\mathrm{GHG}}(\\mathrm{WTD}_k)\\bigr) \\cdot \\mathrm{area\\_ha} \\cdot
      \\mathrm{carbon\\_price}.
```

Positive annual values represent climate-regulation benefits from avoided emissions;
negative values represent net additional emissions relative to `baseline_wtd_cm`.
"""
function peatland_service_account(model::PeatlandWaterTableModel,
                                  wtd_schedule_cm::AbstractVector{<:Real};
                                  area_ha::Real=1.0,
                                  carbon_price::Real=80.0,
                                  baseline_wtd_cm::Real=40.0,
                                  service_name::Union{Symbol,AbstractString}=:peatland_ghg_avoidance,
                                  times::Union{Nothing,AbstractVector{<:Real}}=nothing,
                                  account_name::Union{Symbol,AbstractString}=:peatland_restoration,
                                  unit::AbstractString="currency/yr")
    n = length(wtd_schedule_cm)
    n >= 1 || throw(ArgumentError("wtd_schedule_cm must be non-empty"))
    area = Float64(area_ha)
    (isfinite(area) && area > 0.0) ||
        throw(ArgumentError("area_ha must be finite and > 0, got $area_ha"))
    price = Float64(carbon_price)
    (isfinite(price) && price >= 0.0) ||
        throw(ArgumentError("carbon_price must be finite and >= 0, got $carbon_price"))

    ts = if times === nothing
        Float64[Float64(k - 1) for k in 1:n]
    else
        length(times) == n ||
            throw(ArgumentError("times (length $(length(times))) must match wtd_schedule_cm (length $n)"))
        Float64.(times)
    end

    base_ghg = peatland_carbon_balance(model, baseline_wtd_cm).net_ghg_tCO2e_ha_yr
    scale = area * price
    values = Vector{Float64}(undef, n)
    @inbounds for k in 1:n
        sched_ghg = peatland_carbon_balance(model, wtd_schedule_cm[k]).net_ghg_tCO2e_ha_yr
        values[k] = (base_ghg - sched_ghg) * scale
    end

    flow = EcosystemServiceFlow(Symbol(service_name), :regulating, ts, values; unit=unit)
    return EcosystemServiceAccount([flow]; name=Symbol(account_name))
end
