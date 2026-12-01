# Ecosystem interfaces: EcologicalInterfaces adapter verbs, weak-dependency extension
# stubs (zero precompilation method overwrites), Tables.jl row tables, and Base.show displays.

# ------------------------------------------------------------------------------
# Typed Management Actions (EcologicalInterfaces.AbstractEcologicalAction)
# ------------------------------------------------------------------------------

"""
    FleetEffortAction(name, effort)
    FleetEffortAction(effort)

An `EcologicalInterfaces.AbstractEcologicalAction` scaling fishing fleet effort in an
[`EcosimModel`](@ref). `effort` may be a scalar multiplier, a length-`n_fleets` vector, or
a time-dependent callable `E(t)`.
"""
struct FleetEffortAction{E} <: AbstractEcologicalAction
    name::Symbol
    effort::E
    function FleetEffortAction(name::Union{Symbol,AbstractString}, effort::E) where {E}
        if effort isa Real
            (isfinite(effort) && effort >= 0.0) ||
                throw(ArgumentError("effort multiplier must be finite and nonnegative, got $effort"))
        elseif effort isa AbstractVector{<:Real}
            all(x -> isfinite(x) && x >= 0.0, effort) ||
                throw(ArgumentError("all effort multipliers must be finite and nonnegative"))
            effort = Float64.(effort)
            return new{Vector{Float64}}(Symbol(name), effort)
        end
        return new{E}(Symbol(name), effort)
    end
end
FleetEffortAction(effort) = FleetEffortAction(:fleet_effort, effort)

"""
    EnergeticsParameterAction(name, updates::NamedTuple)

An `EcologicalInterfaces.AbstractEcologicalAction` updating named parameters of an
[`NPZDModel`](@ref), [`LoladzeModel`](@ref), [`StandardDEB`](@ref), [`GUTSModel`](@ref), or
[`EcosimModel`](@ref) (for example nutrient-loading abatement `external_input = 0.02`,
light attenuation `K = 0.4`, or toxicant remediation `default_concentration = 0.5`).
"""
struct EnergeticsParameterAction{NT<:NamedTuple} <: AbstractEcologicalAction
    name::Symbol
    updates::NT
    function EnergeticsParameterAction(name::Union{Symbol,AbstractString},
                                       updates::NT) where {NT<:NamedTuple}
        return new{NT}(Symbol(name), updates)
    end
end

# ------------------------------------------------------------------------------
# EcologicalInterfaces Adapter Verbs
# ------------------------------------------------------------------------------

function with_parameters(model::EcosimModel, θ::NamedTuple)
    vul = haskey(θ, :vulnerabilities) ? θ.vulnerabilities : model.vulnerabilities
    pf = haskey(θ, :primary_forcing) ? θ.primary_forcing : model.primary_forcing
    fe = haskey(θ, :fleet_effort) ? θ.fleet_effort : model.fleet_effort
    rmax = haskey(θ, :producer_rmax) ? θ.producer_rmax : model.producer_rmax
    return EcosimModel(model.balance; vulnerabilities=vul, primary_forcing=pf,
                       fleet_effort=fe, producer_rmax=rmax)
end

function apply_action(model::EcosimModel, action::FleetEffortAction)
    return with_parameters(model, (; fleet_effort=action.effort))
end

function apply_action(model::EcosimModel, action::EnergeticsParameterAction)
    return with_parameters(model, action.updates)
end

function apply_action(model::EcosimModel, action::NamedTuple)
    return with_parameters(model, action)
end

function simulate(model::EcosimModel; rng::AbstractRNG=Xoshiro(1),
                  tspan::Tuple{Real,Real}=(0.0, 50.0), dt::Real=0.05)
    _ = rng
    return simulate_ecosim(model; tspan, dt)
end

function outcome(sim::EcosimSimulation)
    n_liv = count(r -> r !== :detritus, sim.model.roles)
    liv_rel = Float64[sim.relative_biomass[i]
                      for i in eachindex(sim.model.roles)
                      if sim.model.roles[i] !== :detritus]
    n_col = length(sim.collapsed_groups)
    return (; total_yield=sim.total_yield,
            final_total_biomass=sum(sim.final_biomass),
            min_relative_biomass=isempty(liv_rel) ? 1.0 : minimum(liv_rel),
            mean_relative_biomass=isempty(liv_rel) ? 1.0 : mean(liv_rel),
            n_collapsed=Float64(n_col),
            persistence_fraction=n_liv > 0 ? 1.0 - n_col / n_liv : 1.0)
end

function parameter_draws(model::EcosimModel)
    v_active = Float64[model.vulnerabilities[i, j]
                       for i in axes(model.baseline_flows, 1),
                           j in axes(model.baseline_flows, 2)
                       if model.baseline_flows[i, j] > 0.0]
    v_mean = isempty(v_active) ? 2.0 : mean(v_active)
    pf0 = mean(_eval_primary_forcing(model.primary_forcing, 0.0, length(model.names)))
    return (; vulnerability=[v_mean], primary_forcing=[pf0])
end

draw_weights(::EcosimModel) = Float64[1.0]

function _ecosim_group_index(sim::EcosimSimulation, sp::Symbol)
    idx = findfirst(==(sp), sim.model.names)
    idx === nothing &&
        throw(ArgumentError("unknown group :$sp; available groups: $(sim.model.names)"))
    return idx
end

function _ecosim_group_index(sim::EcosimSimulation, sp::Integer)
    idx = Int(sp)
    n = length(sim.model.names)
    (1 <= idx <= n) || throw(BoundsError(sim.model.names, idx))
    return idx
end

function species_trajectory(sim::EcosimSimulation, sp::Union{Integer,Symbol})
    idx = _ecosim_group_index(sim, sp)
    return sim.biomass[:, idx]
end

function final_abundance(sim::EcosimSimulation)
    out = Dict{Symbol,Float64}()
    sizehint!(out, length(sim.model.names))
    for i in eachindex(sim.model.names)
        out[sim.model.names[i]] = sim.final_biomass[i]
    end
    return out
end

function final_abundance(sim::EcosimSimulation, sp::Union{Integer,Symbol})
    idx = _ecosim_group_index(sim, sp)
    return sim.final_biomass[idx]
end

# NPZDModel adapter verbs
function with_parameters(model::NPZDModel, θ::NamedTuple)
    return NPZDModel(; v_max=get(θ, :v_max, model.v_max),
                     k_n=get(θ, :k_n, model.k_n),
                     g_max=get(θ, :g_max, model.g_max),
                     k_p=get(θ, :k_p, model.k_p),
                     assimilation=get(θ, :assimilation, model.assimilation),
                     m_p=get(θ, :m_p, model.m_p),
                     e_z=get(θ, :e_z, model.e_z),
                     m_z=get(θ, :m_z, model.m_z),
                     m_z_quad=get(θ, :m_z_quad, model.m_z_quad),
                     remin=get(θ, :remin, model.remin),
                     external_input=get(θ, :external_input, model.external_input),
                     sinking_loss=get(θ, :sinking_loss, model.sinking_loss),
                     initial_state=get(θ, :initial_state, model.initial_state))
end

function apply_action(model::NPZDModel, action::EnergeticsParameterAction)
    return with_parameters(model, action.updates)
end
apply_action(model::NPZDModel, action::NamedTuple) = with_parameters(model, action)

function simulate(model::NPZDModel; rng::AbstractRNG=Xoshiro(1),
                  tspan::Tuple{Real,Real}=(0.0, 200.0), dt::Real=0.05)
    _ = rng
    return simulate_npzd(model; tspan, dt)
end

function outcome(sim::NPZDSimulation)
    return (; final_N=sim.N[end], final_P=sim.P[end], final_Z=sim.Z[end],
            final_D=sim.D[end], max_P=maximum(sim.P),
            total_mass=sim.total_mass[end], max_mass_drift=sim.max_mass_drift)
end

function parameter_draws(model::NPZDModel)
    return (; v_max=[model.v_max], g_max=[model.g_max], remin=[model.remin],
            external_input=[model.external_input])
end

draw_weights(::NPZDModel) = Float64[1.0]

# LoladzeModel adapter verbs
function with_parameters(model::LoladzeModel, θ::NamedTuple)
    return LoladzeModel(; b=get(θ, :b, model.b),
                        K=get(θ, :K, model.K),
                        P_total=get(θ, :P_total, model.P_total),
                        q=get(θ, :q, model.q),
                        theta=get(θ, :theta, model.theta),
                        c=get(θ, :c, model.c),
                        a=get(θ, :a, model.a),
                        e_hat=get(θ, :e_hat, model.e_hat),
                        d=get(θ, :d, model.d),
                        initial_state=get(θ, :initial_state, model.initial_state))
end

function apply_action(model::LoladzeModel, action::EnergeticsParameterAction)
    return with_parameters(model, action.updates)
end
apply_action(model::LoladzeModel, action::NamedTuple) = with_parameters(model, action)

function simulate(model::LoladzeModel; rng::AbstractRNG=Xoshiro(1),
                  tspan::Tuple{Real,Real}=(0.0, 400.0), dt::Real=0.05)
    _ = rng
    return simulate_loladze(model; tspan, dt)
end

function outcome(sim::LoladzeSimulation)
    n = length(sim.times)
    i0 = max(1, div(n, 2))
    x_tail = view(sim.producer, i0:n)
    y_tail = view(sim.grazer, i0:n)
    return (; final_producer=sim.producer[end],
            final_grazer=sim.grazer[end],
            mean_grazer=mean(y_tail),
            min_grazer=minimum(y_tail),
            amplitude_producer=maximum(x_tail) - minimum(x_tail),
            amplitude_grazer=maximum(y_tail) - minimum(y_tail),
            grazer_persisted=sim.grazer_persisted ? 1.0 : 0.0)
end

function parameter_draws(model::LoladzeModel)
    return (; K=[model.K], P_total=[model.P_total], b=[model.b], d=[model.d])
end

draw_weights(::LoladzeModel) = Float64[1.0]

# GUTSModel adapter verbs
function with_parameters(model::GUTSModel, θ::NamedTuple)
    return GUTSModel(; variant=get(θ, :variant, model.variant),
                     kd=get(θ, :kd, model.kd),
                     hb=get(θ, :hb, model.hb),
                     bw=get(θ, :bw, model.bw),
                     zw=get(θ, :zw, model.zw),
                     mw=get(θ, :mw, model.mw),
                     beta=get(θ, :beta, model.beta),
                     default_concentration=get(θ, :default_concentration,
                                               model.default_concentration))
end

function apply_action(model::GUTSModel, action::EnergeticsParameterAction)
    return with_parameters(model, action.updates)
end
apply_action(model::GUTSModel, action::NamedTuple) = with_parameters(model, action)

function simulate(model::GUTSModel; rng::AbstractRNG=Xoshiro(1),
                  tspan::Tuple{Real,Real}=(0.0, 10.0), dt::Real=0.01)
    _ = rng
    return simulate_guts(model, model.default_concentration; tspan, dt)
end

function outcome(sim::GUTSSimulation)
    return (; final_survival=sim.survival[end],
            min_survival=minimum(sim.survival),
            max_damage=sim.max_damage[end],
            final_damage=sim.damage[end])
end

function parameter_draws(model::GUTSModel)
    return (; kd=[model.kd], hb=[model.hb],
            default_concentration=[model.default_concentration])
end

draw_weights(::GUTSModel) = Float64[1.0]

# ------------------------------------------------------------------------------
# Weak-Dependency Extension Stubs (Zero Precompilation Method Overwrites)
# ------------------------------------------------------------------------------

"""
    ecosim_decision_problem(model::EcosimModel, actions, scenarios;
                            utility = :total_yield, tspan = (0.0, 50.0), dt = 0.1,
                            belief = nothing, baseline = nothing)

Evaluate candidate multi-fleet harvest or forcing `actions` across ecological parameter
`scenarios` in `model` and construct a `DecisionAnalysis.DecisionProblem`.

- `actions`: vector of `name => action` pairs (or `NamedTuple`) where each `action` is a
  [`FleetEffortAction`](@ref), effort multiplier/vector, [`EnergeticsParameterAction`](@ref),
  `NamedTuple`, or `no_intervention`.
- `scenarios`: vector of `name => θ::NamedTuple` pairs (or `NamedTuple` of `NamedTuple`s)
  specifying uncertain parameters passed to `with_parameters(model, θ)` (such as
  `vulnerabilities` or `primary_forcing`).
- `utility`: `:total_yield`, `:final_total_biomass`, `:persistence_fraction`, or a callable
  `f(sim::EcosimSimulation) -> Real`.

Implemented by `EcosystemEnergeticsDecisionAnalysisExt` when `DecisionAnalysis` is loaded;
throws [`MissingEnergeticsExtensionError`](@ref) otherwise.
"""
function ecosim_decision_problem(model::EcosimModel, actions, scenarios;
                                 utility::Union{Symbol,Function}=:total_yield,
                                 tspan::Tuple{Real,Real}=(0.0, 50.0),
                                 dt::Real=0.1,
                                 belief=nothing,
                                 baseline::Union{Nothing,Symbol,AbstractString}=nothing)
    ext = Base.get_extension(EcosystemEnergetics, :EcosystemEnergeticsDecisionAnalysisExt)
    ext === nothing &&
        throw(MissingEnergeticsExtensionError(:ecosim_decision_problem, :DecisionAnalysis))
    return ext._ecosim_decision_problem(model, actions, scenarios; utility, tspan, dt,
                                        belief, baseline)
end

"""
    natural_capital_decision_problem(action_accounts, discount_schedules;
                                     quadrature = :trapezoidal, belief = nothing,
                                     baseline = nothing)

Construct a `DecisionAnalysis.DecisionProblem` comparing candidate management policies
(`action_accounts`, each mapping an action name to an [`EcosystemServiceAccount`](@ref))
across competing discount schedules or valuation states (`discount_schedules`, each mapping
a state name to a rate, [`AbstractDiscountSchedule`](@ref), or callable discount factor).

Implemented by `EcosystemEnergeticsDecisionAnalysisExt` when `DecisionAnalysis` is loaded;
throws [`MissingEnergeticsExtensionError`](@ref) otherwise.
"""
function natural_capital_decision_problem(action_accounts, discount_schedules;
                                          quadrature::Symbol=:trapezoidal,
                                          belief=nothing,
                                          baseline::Union{Nothing,Symbol,
                                                          AbstractString}=nothing)
    ext = Base.get_extension(EcosystemEnergetics, :EcosystemEnergeticsDecisionAnalysisExt)
    ext === nothing &&
        throw(MissingEnergeticsExtensionError(:natural_capital_decision_problem,
                                              :DecisionAnalysis))
    return ext._natural_capital_decision_problem(action_accounts, discount_schedules;
                                                 quadrature, belief, baseline)
end

"""
    ecosim_operating_model(model::EcosimModel; target_group, fleet_index = 1,
                           dt = 1.0, n_substeps = 10, max_effort = 10.0,
                           b_msy = nothing, b_lim = nothing,
                           collapse_threshold = nothing, params = nothing,
                           model_weights = nothing, name = :ecosim_om)

Wrap an [`EcosimModel`](@ref) as an `AdaptiveManagement.OperatingModel` for closed-loop
Management Strategy Evaluation (`AdaptiveManagement.run_mse`, `compare_procedures`) with
harvest control rules acting on `target_group` (group `Symbol` or index) via `fleet_index`.

Implemented by `EcosystemEnergeticsAdaptiveManagementExt` when `AdaptiveManagement` is
loaded; throws [`MissingEnergeticsExtensionError`](@ref) otherwise.
"""
function ecosim_operating_model(model::EcosimModel;
                                target_group::Union{Symbol,Integer},
                                fleet_index::Integer=1,
                                dt::Real=1.0,
                                n_substeps::Integer=10,
                                max_effort::Real=10.0,
                                b_msy::Union{Nothing,Real}=nothing,
                                b_lim::Union{Nothing,Real}=nothing,
                                collapse_threshold::Union{Nothing,Real}=nothing,
                                params=nothing,
                                model_weights::Union{Nothing,AbstractVector{<:Real}}=nothing,
                                name::Symbol=:ecosim_om)
    ext = Base.get_extension(EcosystemEnergetics,
                             :EcosystemEnergeticsAdaptiveManagementExt)
    ext === nothing &&
        throw(MissingEnergeticsExtensionError(:ecosim_operating_model, :AdaptiveManagement))
    return ext._ecosim_operating_model(model; target_group, fleet_index, dt, n_substeps,
                                       max_effort, b_msy, b_lim, collapse_threshold,
                                       params, model_weights, name)
end

"""
    to_ode_problem(model; tspan = nothing, u0 = nothing, kwargs...)

Convert an [`EcosimModel`](@ref), [`NPZDModel`](@ref), [`LoladzeModel`](@ref),
[`StandardDEB`](@ref), or [`GUTSModel`](@ref) into a `SciMLBase.ODEProblem` ready for
SciML solvers (`OrdinaryDiffEq.jl`) or `ResilienceCore.linearise(::ODEProblem)`.

Implemented by `EcosystemEnergeticsSciMLBaseExt` when `SciMLBase` is loaded; throws
[`MissingEnergeticsExtensionError`](@ref) otherwise.
"""
function to_ode_problem(model::Union{EcosimModel,NPZDModel,LoladzeModel,StandardDEB,
                                     GUTSModel};
                        tspan::Union{Nothing,Tuple{Real,Real}}=nothing,
                        u0::Union{Nothing,AbstractVector{<:Real}}=nothing,
                        kwargs...)
    ext = Base.get_extension(EcosystemEnergetics, :EcosystemEnergeticsSciMLBaseExt)
    ext === nothing &&
        throw(MissingEnergeticsExtensionError(:to_ode_problem, :SciMLBase))
    return ext._to_ode_problem(model; tspan, u0, kwargs...)
end

# ------------------------------------------------------------------------------
# Tables.jl Row Interfaces
# ------------------------------------------------------------------------------

Tables.istable(::Type{EcopathBalance}) = true
Tables.rowaccess(::Type{EcopathBalance}) = true
function Tables.rows(b::EcopathBalance)
    return [(; name=b.names[i], role=b.roles[i], biomass=b.biomass[i], pb=b.pb[i],
             qb=b.qb[i], ee=b.ee[i], ge=b.ge[i], production=b.production[i],
             consumption=b.consumption[i], respiration=b.respiration[i],
             other_mortality=b.other_mortality[i],
             fishing_mortality=sum(view(b.fishing_mortality, i, :)))
            for i in eachindex(b.names)]
end

Tables.istable(::Type{TrophicSummary}) = true
Tables.rowaccess(::Type{TrophicSummary}) = true
function Tables.rows(ts::TrophicSummary)
    return [(; name=ts.names[i], trophic_level=ts.trophic_level[i],
             omnivory_index=ts.omnivory_index[i]) for i in eachindex(ts.names)]
end

Tables.istable(::Type{EcosimSimulation}) = true
Tables.rowaccess(::Type{EcosimSimulation}) = true
function Tables.rows(sim::EcosimSimulation)
    return [(; time=sim.times[k],
             total_biomass=sum(view(sim.biomass, k, :)),
             total_catch_rate=sum(view(sim.catches, k, :)))
            for k in eachindex(sim.times)]
end

Tables.istable(::Type{NPZDSimulation}) = true
Tables.rowaccess(::Type{NPZDSimulation}) = true
function Tables.rows(sim::NPZDSimulation)
    return [(; time=sim.times[k], N=sim.N[k], P=sim.P[k], Z=sim.Z[k], D=sim.D[k],
             total_mass=sim.total_mass[k]) for k in eachindex(sim.times)]
end

Tables.istable(::Type{LoladzeSimulation}) = true
Tables.rowaccess(::Type{LoladzeSimulation}) = true
function Tables.rows(sim::LoladzeSimulation)
    return [(; time=sim.times[k], producer=sim.producer[k], grazer=sim.grazer[k],
             quota=sim.quota[k]) for k in eachindex(sim.times)]
end

Tables.istable(::Type{DEBSimulation}) = true
Tables.rowaccess(::Type{DEBSimulation}) = true
function Tables.rows(sim::DEBSimulation)
    return [(; time=sim.times[k], E=sim.E[k], L=sim.L[k], E_H=sim.E_H[k],
             E_R=sim.E_R[k], scaled_reserve=sim.scaled_reserve[k],
             reproduction_rate=sim.reproduction_rate[k]) for k in eachindex(sim.times)]
end

Tables.istable(::Type{GUTSSimulation}) = true
Tables.rowaccess(::Type{GUTSSimulation}) = true
function Tables.rows(sim::GUTSSimulation)
    return [(; time=sim.times[k], concentration=sim.concentration[k],
             damage=sim.damage[k], max_damage=sim.max_damage[k],
             hazard=sim.hazard[k], survival=sim.survival[k])
            for k in eachindex(sim.times)]
end

Tables.istable(::Type{NaturalCapitalValuation}) = true
Tables.rowaccess(::Type{NaturalCapitalValuation}) = true
function Tables.rows(v::NaturalCapitalValuation)
    denom = abs(v.total_npv) > 0.0 ? v.total_npv : 1.0
    return [(; service=v.service_names[j], category=v.categories[j],
             npv=v.service_npvs[j], share=v.service_npvs[j] / denom)
            for j in eachindex(v.service_names)]
end

Tables.istable(::Type{PeatlandCarbonResult}) = true
Tables.rowaccess(::Type{PeatlandCarbonResult}) = true
function Tables.rows(r::PeatlandCarbonResult)
    return [(; wtd_cm=r.wtd_cm, co2_flux_tCO2_ha_yr=r.co2_flux_tCO2_ha_yr,
             ch4_flux_kgCH4_ha_yr=r.ch4_flux_kgCH4_ha_yr,
             ch4_co2e_tCO2e_ha_yr=r.ch4_co2e_tCO2e_ha_yr,
             net_ghg_tCO2e_ha_yr=r.net_ghg_tCO2e_ha_yr,
             doc_export_tC_ha_yr=r.doc_export_tC_ha_yr,
             net_carbon_balance_tC_ha_yr=r.net_carbon_balance_tC_ha_yr,
             clymo_catotelm_input_tC_ha_yr=r.clymo_catotelm_input_tC_ha_yr,
             clymo_asymptotic_mass_tC_ha=r.clymo_asymptotic_mass_tC_ha)]
end

# ------------------------------------------------------------------------------
# Clean Base.show Displays (Compact + Plain Text / Markdown / HTML)
# ------------------------------------------------------------------------------

_fmt_num(x::AbstractFloat) = isfinite(x) ? string(round(x; sigdigits=5)) : string(x)
_fmt_num(x::Integer) = string(x)
_fmt_num(x::Symbol) = String(x)
_fmt_num(x) = string(x)

function _print_plain_tbl(io::IO, title::AbstractString, header::Vector{String},
                          rows::Vector{Vector{String}})
    println(io, title)
    widths = [maximum(length, vcat(header[j], [r[j] for r in rows]))
              for j in eachindex(header)]
    println(io, "  ",
            join((j == 1 ? rpad(header[j], widths[j]) : lpad(header[j], widths[j])
                  for j in eachindex(header)), "  "))
    println(io, "  ", join(("-"^widths[j] for j in eachindex(header)), "  "))
    for r in rows
        println(io, "  ",
                join((j == 1 ? rpad(r[j], widths[j]) : lpad(r[j], widths[j])
                      for j in eachindex(header)), "  "))
    end
    return nothing
end

function _print_md_tbl(io::IO, title::AbstractString, header::Vector{String},
                       rows::Vector{Vector{String}})
    println(io, "**", title, "**\n")
    println(io, "| ", join(header, " | "), " |")
    println(io, "|:--", repeat("|--:", length(header) - 1), "|")
    for r in rows
        println(io, "| ", join(r, " | "), " |")
    end
    return nothing
end

function _print_html_tbl(io::IO, title::AbstractString, header::Vector{String},
                         rows::Vector{Vector{String}})
    println(io, "<p><strong>", title, "</strong></p>")
    println(io, "<table><thead><tr>",
            join(("<th style=\"text-align:$(j == 1 ? "left" : "right");\">$(header[j])</th>"
                  for j in eachindex(header))), "</tr></thead><tbody>")
    for r in rows
        println(io, "<tr>",
                join(("<td style=\"text-align:$(j == 1 ? "left" : "right");\">$(r[j])</td>"
                      for j in eachindex(header))), "</tr>")
    end
    println(io, "</tbody></table>")
    return nothing
end

function Base.show(io::IO, g::EcopathGroup)
    return print(io, "EcopathGroup(:", g.name, ", :", g.role, ", B=", g.biomass,
                 ", P/B=", g.pb, ", Q/B=", g.qb, ", EE=", g.ee, ")")
end

function Base.show(io::IO, m::EcopathModel)
    return print(io, "EcopathModel(", n_groups(m), " groups, ", n_fleets(m), " fleets)")
end

function Base.show(io::IO, b::EcopathBalance)
    return print(io, "EcopathBalance(", length(b.names), " groups, total_B=",
                 _fmt_num(sum(b.biomass)), ", max_EE=", _fmt_num(maximum(b.ee)), ")")
end

function Base.show(io::IO, net::FlowNetwork)
    return print(io, "FlowNetwork(", n_compartments(net), " compartments, balanced=",
                 is_balanced(net), ")")
end

function Base.show(io::IO, m::ENAMetrics)
    return print(io, "ENAMetrics(TST=", _fmt_num(m.total_throughflow), ", T..=",
                 _fmt_num(m.total_throughput), ", FCI=", _fmt_num(m.finn_cycling_index),
                 ", A/C=", _fmt_num(m.relative_ascendency), ")")
end

function Base.show(io::IO, m::EcosimModel)
    return print(io, "EcosimModel(", length(m.names), " groups, ", length(m.fleet_names),
                 " fleets)")
end

function Base.show(io::IO, sim::EcosimSimulation)
    return print(io, "EcosimSimulation(", length(sim.times), " steps, yield=",
                 _fmt_num(sim.total_yield), ", collapsed=", length(sim.collapsed_groups),
                 ")")
end

function Base.show(io::IO, m::NPZDModel)
    return print(io, "NPZDModel(closed=", m.external_input == 0.0 && m.sinking_loss == 0.0,
                 ", M0=", _fmt_num(sum(m.initial_state)), ")")
end

function Base.show(io::IO, m::LoladzeModel)
    return print(io, "LoladzeModel(K=", _fmt_num(m.K), ", P_total=", _fmt_num(m.P_total),
                 ", q=", _fmt_num(m.q), ", theta=", _fmt_num(m.theta), ")")
end

function Base.show(io::IO, m::StandardDEB)
    cp = deb_compound_parameters(m)
    return print(io, "StandardDEB(f=", _fmt_num(m.f), ", L_m=", _fmt_num(cp.L_m),
                 ", L_inf=", _fmt_num(cp.L_inf), ", kappa=", _fmt_num(m.kappa), ")")
end

function Base.show(io::IO, m::GUTSModel)
    return print(io, "GUTSModel(:", m.variant, ", kd=", _fmt_num(m.kd), ", hb=",
                 _fmt_num(m.hb), ")")
end

function Base.show(io::IO, w::WeitzmanDiscount)
    return print(io, "WeitzmanDiscount(t=", _fmt_num(w.t), ", A(t)=", _fmt_num(w.factor),
                 ", r_CE(t)=", _fmt_num(w.forward_rate), ", min_r=", _fmt_num(w.min_rate),
                 ")")
end

function Base.show(io::IO, v::NaturalCapitalValuation)
    return print(io, "NaturalCapitalValuation(:", v.account_name, ", :", v.schedule_name,
                 ", total_npv=", _fmt_num(v.total_npv), ")")
end

function Base.show(io::IO, m::PeatlandWaterTableModel)
    return print(io, "PeatlandWaterTableModel(co2_slope=",
                 _fmt_num(m.co2_slope_t_per_ha_yr_per_cm), ", ch4_max=",
                 _fmt_num(m.ch4_max_kg_per_ha_yr), ", npp=",
                 _fmt_num(m.acrotelm_npp_tC_per_ha_yr), ", gwp100=",
                 _fmt_num(m.gwp100_ch4), ")")
end

function Base.show(io::IO, r::PeatlandCarbonResult)
    return print(io, "PeatlandCarbonResult(wtd=", _fmt_num(r.wtd_cm), " cm, net_ghg=",
                 _fmt_num(r.net_ghg_tCO2e_ha_yr), " tCO2e/ha/yr, necb=",
                 _fmt_num(r.net_carbon_balance_tC_ha_yr), " tC/ha/yr)")
end

function _tbl_data(b::EcopathBalance)
    title = "EcopathBalance ($(length(b.names)) groups, total B = $(_fmt_num(sum(b.biomass))))"
    header = ["group", "role", "B", "P/B", "Q/B", "EE", "GE", "R"]
    rows = Vector{String}[[String(b.names[i]), String(b.roles[i]), _fmt_num(b.biomass[i]),
                           _fmt_num(b.pb[i]), _fmt_num(b.qb[i]), _fmt_num(b.ee[i]),
                           _fmt_num(b.ge[i]), _fmt_num(b.respiration[i])]
                          for i in eachindex(b.names)]
    return title, header, rows
end

function _tbl_data(m::ENAMetrics)
    title = "ENAMetrics ($(length(m.names)) compartments, base = $(_fmt_num(m.log_base)))"
    header = ["metric", "value"]
    rows = Vector{String}[["Total System Throughflow (TST)", _fmt_num(m.total_throughflow)],
                          ["Total System Throughput (T..)", _fmt_num(m.total_throughput)],
                          ["Finn Cycling Index (FCI)", _fmt_num(m.finn_cycling_index)],
                          ["Average Path Length (APL)", _fmt_num(m.average_path_length)],
                          ["Average Mutual Information (AMI)", _fmt_num(m.ami)],
                          ["Ascendency (A)", _fmt_num(m.ascendency)],
                          ["Development Capacity (C)", _fmt_num(m.capacity)],
                          ["System Overhead (Phi)", _fmt_num(m.overhead)],
                          ["Relative Ascendency (A/C)", _fmt_num(m.relative_ascendency)]]
    return title, header, rows
end

function _tbl_data(v::NaturalCapitalValuation)
    title = "NaturalCapitalValuation (:$(v.account_name), :$(v.schedule_name), total = $(_fmt_num(v.total_npv)))"
    header = ["service", "category", "NPV", "share"]
    denom = abs(v.total_npv) > 0.0 ? v.total_npv : 1.0
    rows = Vector{String}[[String(v.service_names[j]), String(v.categories[j]),
                           _fmt_num(v.service_npvs[j]),
                           _fmt_num(v.service_npvs[j] / denom)]
                          for j in eachindex(v.service_names)]
    return title, header, rows
end

for T in (:EcopathBalance, :ENAMetrics, :NaturalCapitalValuation)
    @eval begin
        function Base.show(io::IO, ::MIME"text/plain", x::$T)
            t, h, r = _tbl_data(x)
            return _print_plain_tbl(io, t, h, r)
        end
        function Base.show(io::IO, ::MIME"text/markdown", x::$T)
            t, h, r = _tbl_data(x)
            return _print_md_tbl(io, t, h, r)
        end
        function Base.show(io::IO, ::MIME"text/html", x::$T)
            t, h, r = _tbl_data(x)
            return _print_html_tbl(io, t, h, r)
        end
    end
end
