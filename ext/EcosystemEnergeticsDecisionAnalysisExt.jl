module EcosystemEnergeticsDecisionAnalysisExt

using DecisionAnalysis: DecisionAnalysis
using EcosystemEnergetics: EcosystemEnergetics, EcosimModel, EcosimSimulation,
                           EcosystemServiceAccount, EnergeticsParameterAction,
                           FleetEffortAction, NoIntervention, apply_action,
                           natural_capital_npv, outcome, simulate_ecosim, with_parameters

function _normalise_named_pairs(items, label::AbstractString)
    if items isa NamedTuple
        return Pair{Symbol,Any}[Symbol(k) => v for (k, v) in pairs(items)]
    end
    out = Pair{Symbol,Any}[]
    for item in items
        item isa Pair ||
            throw(ArgumentError("$label must be a NamedTuple or collection of `name => value` pairs"))
        push!(out, Symbol(first(item)) => last(item))
    end
    isempty(out) && throw(ArgumentError("$label must not be empty"))
    nms = Symbol[first(p) for p in out]
    allunique(nms) || throw(ArgumentError("$label names must be distinct: $nms"))
    return out
end

function _apply_ecosim_action(model::EcosimModel, action)
    if action isa NoIntervention
        return model
    elseif action isa FleetEffortAction || action isa EnergeticsParameterAction ||
           action isa NamedTuple
        return apply_action(model, action)
    elseif action isa Real || action isa AbstractVector{<:Real} || action isa Function
        return apply_action(model, FleetEffortAction(:effort, action))
    end
    return throw(ArgumentError("unsupported Ecosim action type $(typeof(action))"))
end

function _eval_ecosim_utility(sim::EcosimSimulation, utility)
    if utility isa Function
        return Float64(utility(sim))
    end
    o = outcome(sim)
    if utility === :total_yield
        return Float64(o.total_yield)
    elseif utility === :final_total_biomass
        return Float64(o.final_total_biomass)
    elseif utility === :persistence_fraction
        return Float64(o.persistence_fraction)
    elseif utility === :min_relative_biomass
        return Float64(o.min_relative_biomass)
    elseif utility === :mean_relative_biomass
        return Float64(o.mean_relative_biomass)
    end
    return throw(ArgumentError("unsupported utility :$utility; use :total_yield, :final_total_biomass, :persistence_fraction, :min_relative_biomass, :mean_relative_biomass, or a callable f(sim) -> Real"))
end

function _ecosim_decision_problem(model::EcosimModel, actions, scenarios;
                                  utility::Union{Symbol,Function}=:total_yield,
                                  tspan::Tuple{Real,Real}=(0.0, 50.0),
                                  dt::Real=0.1,
                                  belief=nothing,
                                  baseline::Union{Nothing,Symbol,AbstractString}=nothing)
    act_pairs = _normalise_named_pairs(actions, "actions")
    sc_pairs = _normalise_named_pairs(scenarios, "scenarios")

    act_names = Symbol[first(p) for p in act_pairs]
    sc_names = Symbol[first(p) for p in sc_pairs]
    nA = length(act_pairs)
    nS = length(sc_pairs)
    Q = Matrix{Float64}(undef, nA, nS)

    for s in 1:nS
        θ = last(sc_pairs[s])
        θ isa NamedTuple ||
            throw(ArgumentError("scenario :$(sc_names[s]) must be a NamedTuple of parameter overrides"))
        m_s = with_parameters(model, θ)
        for a in 1:nA
            m_as = _apply_ecosim_action(m_s, last(act_pairs[a]))
            sim = simulate_ecosim(m_as; tspan, dt)
            Q[a, s] = _eval_ecosim_utility(sim, utility)
        end
    end

    pt = DecisionAnalysis.PayoffTable(act_names, sc_names, Q)
    bel = belief === nothing ?
          DecisionAnalysis.FiniteBelief(sc_names, fill(1.0 / nS, nS)) : belief
    base_sym = baseline === nothing ? nothing : Symbol(baseline)
    return DecisionAnalysis.DecisionProblem(pt, bel; baseline=base_sym)
end

function _natural_capital_decision_problem(action_accounts, discount_schedules;
                                           quadrature::Symbol=:trapezoidal,
                                           belief=nothing,
                                           baseline::Union{Nothing,Symbol,
                                                           AbstractString}=nothing)
    acc_pairs = _normalise_named_pairs(action_accounts, "action_accounts")
    sch_pairs = _normalise_named_pairs(discount_schedules, "discount_schedules")

    act_names = Symbol[first(p) for p in acc_pairs]
    st_names = Symbol[first(p) for p in sch_pairs]
    nA = length(acc_pairs)
    nS = length(sch_pairs)
    Q = Matrix{Float64}(undef, nA, nS)

    for a in 1:nA
        acc = last(acc_pairs[a])
        acc isa EcosystemServiceAccount ||
            throw(ArgumentError("action :$(act_names[a]) must map to an EcosystemServiceAccount"))
        for s in 1:nS
            val = natural_capital_npv(acc, last(sch_pairs[s]); quadrature)
            Q[a, s] = val.total_npv
        end
    end

    pt = DecisionAnalysis.PayoffTable(act_names, st_names, Q)
    bel = belief === nothing ?
          DecisionAnalysis.FiniteBelief(st_names, fill(1.0 / nS, nS)) : belief
    base_sym = baseline === nothing ? nothing : Symbol(baseline)
    return DecisionAnalysis.DecisionProblem(pt, bel; baseline=base_sym)
end

end # module EcosystemEnergeticsDecisionAnalysisExt
