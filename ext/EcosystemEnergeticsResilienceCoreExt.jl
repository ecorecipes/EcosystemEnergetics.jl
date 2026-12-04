module EcosystemEnergeticsResilienceCoreExt

using EcosystemEnergetics: EcosystemEnergetics, EcopathBalance, ENAMetrics, EcosimModel,
    LoladzeModel, NPZDModel, NaturalCapitalValuation, ecosim_rhs,
    is_balanced, loladze_equilibrium, loladze_rhs, npzd_rhs,
    simulate_npzd
using ForwardDiff: ForwardDiff
using LinearAlgebra: issuccess, lu, norm
using ResilienceCore: ResilienceCore, ContinuousJacobian, DerivationEvent, ModelLedger

function _check_equilibrium(
        res::AbstractVector{Float64}, u::AbstractVector{Float64},
        tol::Float64, label::AbstractString
    )
    r_inf = norm(res, Inf)
    scale = max(1.0, norm(u, Inf))
    r_inf <= tol * scale ||
        throw(ArgumentError("$label state u is not an equilibrium (‖f(u)‖∞ = $r_inf > $(tol * scale)); pass check = false to linearise anyway"))
    return nothing
end

function _central_fd_jacobian(
        f, x::Vector{Float64}, fd_eps::Float64, idx::Vector{Int}
    )
    (isfinite(fd_eps) && fd_eps > 0.0) ||
        throw(ArgumentError("fd_eps must be positive and finite, got $fd_eps"))
    m = length(idx)
    J = Matrix{Float64}(undef, m, m)
    x_work = copy(x)
    for col in 1:m
        j = idx[col]
        h = fd_eps * max(1.0, abs(x[j]))
        x_work[j] = x[j] + h
        fp = Float64.(f(x_work))
        x_work[j] = x[j] - h
        fm = Float64.(f(x_work))
        x_work[j] = x[j]
        for row in 1:m
            J[row, col] = (fp[idx[row]] - fm[idx[row]]) / (2.0 * h)
        end
    end
    return J
end

function ResilienceCore.linearise(
        model::EcosimModel,
        B_eq::AbstractVector{<:Real} = model.initial_biomass;
        t::Real = 0.0,
        tol::Real = 1.0e-7,
        check::Bool = true,
        equilibrium::Union{Nothing, AbstractVector{<:Real}} = nothing,
        fishing_effort = nothing,
        fleet_effort = nothing,
        primary_forcing = nothing,
        living_only::Bool = false,
        fd_eps::Union{Nothing, Real} = nothing
    )
    (fishing_effort !== nothing && fleet_effort !== nothing) &&
        throw(ArgumentError("specify at most one of `fishing_effort` or `fleet_effort`"))
    eff = fishing_effort !== nothing ? fishing_effort : fleet_effort
    u_vec = Float64.(B_eq)
    n = length(model.names)
    length(u_vec) == n ||
        throw(ArgumentError("biomass vector B_eq has length $(length(u_vec)), expected $n"))
    tf = Float64(t)
    idx = living_only ? findall(r -> r !== :detritus, model.roles) : collect(1:n)
    isempty(idx) &&
        throw(ArgumentError("EcosimModel has no living groups to linearise with living_only = true"))
    if check
        res = Float64.(ecosim_rhs(model, u_vec, tf; fleet_effort = eff, primary_forcing))
        if living_only
            _check_equilibrium(res[idx], u_vec[idx], Float64(tol), "EcosimModel (living)")
        else
            _check_equilibrium(res, u_vec, Float64(tol), "EcosimModel")
        end
    end
    J = if fd_eps === nothing
        J_full = ForwardDiff.jacobian(
            B -> ecosim_rhs(model, B, tf; fleet_effort = eff, primary_forcing),
            u_vec
        )
        living_only ? Matrix{Float64}(J_full[idx, idx]) : Matrix{Float64}(J_full)
    else
        _central_fd_jacobian(
            B -> ecosim_rhs(model, B, tf; fleet_effort = eff, primary_forcing),
            u_vec, Float64(fd_eps), idx
        )
    end
    eq = if equilibrium === nothing
        living_only ? u_vec[idx] : u_vec
    else
        eq_vec = Float64.(equilibrium)
        (living_only && length(eq_vec) == n) ? eq_vec[idx] : eq_vec
    end
    return ContinuousJacobian(J, eq)
end

function _polish_npzd_equilibrium(model::NPZDModel, u_init::Vector{Float64}, tf::Float64)
    u = copy(u_init)
    interior = all(>(1.0e-9), u)
    for _ in 1:25
        f = Float64.(npzd_rhs(model, u, tf))
        norm(f, Inf) < 1.0e-12 && break
        J = ForwardDiff.jacobian(x -> npzd_rhs(model, x, tf), u)
        F = lu(J; check = false)
        issuccess(F) || break
        step = -(F \ f)
        alpha = 1.0
        cur_err = norm(f, Inf)
        while alpha > 1.0e-4
            cand = u .+ alpha .* step
            valid = interior ? all(>(1.0e-9), cand) : all(>=(0.0), cand)
            if valid && norm(Float64.(npzd_rhs(model, cand, tf)), Inf) < cur_err
                u = cand
                break
            end
            alpha *= 0.5
        end
        alpha <= 1.0e-4 && break
    end
    return u
end

function ResilienceCore.linearise(
        model::NPZDModel,
        u::Union{Nothing, AbstractVector{<:Real}} = nothing;
        t::Real = 0.0,
        tol::Real = 1.0e-6,
        check::Bool = true,
        equilibrium::Union{Nothing, AbstractVector{<:Real}} = nothing,
        sim_horizon::Real = 1000.0,
        sim_dt::Real = 0.05
    )
    tf = Float64(t)
    u_vec = if u === nothing
        sim = simulate_npzd(model; tspan = (0.0, Float64(sim_horizon)), dt = Float64(sim_dt))
        u_sim = Float64[sim.N[end], sim.P[end], sim.Z[end], sim.D[end]]
        _polish_npzd_equilibrium(model, u_sim, tf)
    else
        Float64.(u)
    end
    if check
        res = Float64.(npzd_rhs(model, u_vec, tf))
        _check_equilibrium(res, u_vec, Float64(tol), "NPZDModel")
    end
    J = ForwardDiff.jacobian(x -> npzd_rhs(model, x, tf), u_vec)
    eq = equilibrium === nothing ? u_vec : Float64.(equilibrium)
    return ContinuousJacobian(Matrix{Float64}(J), eq)
end

function ResilienceCore.linearise(
        model::LoladzeModel,
        u::Union{Nothing, AbstractVector{<:Real}} = nothing;
        t::Real = 0.0,
        tol::Real = 1.0e-7,
        check::Bool = true,
        equilibrium::Union{Nothing, AbstractVector{<:Real}} = nothing
    )
    u_vec = u === nothing ? loladze_equilibrium(model).state : Float64.(u)
    tf = Float64(t)
    if check
        res = Float64.(loladze_rhs(model, u_vec, tf))
        _check_equilibrium(res, u_vec, Float64(tol), "LoladzeModel")
    end
    J = ForwardDiff.jacobian(x -> loladze_rhs(model, x, tf), u_vec)
    eq = equilibrium === nothing ? u_vec : Float64.(equilibrium)
    return ContinuousJacobian(Matrix{Float64}(J), eq)
end

# ------------------------------------------------------------------------------
# Provenance Derivation Events & Ledgers
# ------------------------------------------------------------------------------

function ResilienceCore.derivation_events(
        bal::EcopathBalance;
        name::Symbol = :ecopath_balance,
        note::AbstractString = ""
    )
    witness = Dict{Symbol, Any}(
        :n_groups => length(bal.names),
        :n_fleets => length(bal.model.fleet_names),
        :total_biomass => sum(bal.biomass),
        :total_production => sum(bal.production),
        :total_consumption => sum(bal.consumption),
        :total_respiration => sum(bal.respiration),
        :max_ee => maximum(bal.ee),
        :min_respiration => minimum(bal.respiration)
    )
    summary_note = isempty(note) ?
        "Ecopath mass balance ($(length(bal.names)) groups, max EE = $(round(maximum(bal.ee); digits = 4)))" :
        String(note)
    ev = DerivationEvent(
        :derive, name;
        inputs = Symbol[:ecopath_model],
        witness = witness,
        verification = :checked_runtime,
        error_bound = 0.0,
        note = summary_note
    )
    return DerivationEvent[ev]
end

function ResilienceCore.derivation_ledger(
        bal::EcopathBalance;
        name::Symbol = :ecopath_balance,
        note::AbstractString = ""
    )
    evs = ResilienceCore.derivation_events(bal; name, note)
    meta = Dict{Symbol, Any}(
        :source => :ecopath_balance,
        :n_groups => length(bal.names),
        :total_biomass => sum(bal.biomass)
    )
    return ModelLedger(name, evs, meta)
end

function ResilienceCore.derivation_events(
        m::ENAMetrics;
        name::Symbol = :ena_metrics,
        note::AbstractString = ""
    )
    witness = Dict{Symbol, Any}(
        :n_compartments => length(m.names),
        :total_throughflow => m.total_throughflow,
        :total_throughput => m.total_throughput,
        :finn_cycling_index => m.finn_cycling_index,
        :ami => m.ami,
        :ascendency => m.ascendency,
        :capacity => m.capacity,
        :overhead => m.overhead,
        :relative_ascendency => m.relative_ascendency
    )
    summary_note = isempty(note) ?
        "ENA metrics ($(length(m.names)) compartments, TST = $(round(m.total_throughflow; digits = 2)), FCI = $(round(m.finn_cycling_index; digits = 4)), A/C = $(round(m.relative_ascendency; digits = 4)))" :
        String(note)
    ev = DerivationEvent(
        :derive, name;
        inputs = Symbol[:flow_network],
        witness = witness,
        verification = :checked_runtime,
        error_bound = 0.0,
        note = summary_note
    )
    return DerivationEvent[ev]
end

function ResilienceCore.derivation_ledger(
        m::ENAMetrics;
        name::Symbol = :ena_metrics,
        note::AbstractString = ""
    )
    evs = ResilienceCore.derivation_events(m; name, note)
    meta = Dict{Symbol, Any}(
        :source => :ena_metrics,
        :n_compartments => length(m.names),
        :log_base => m.log_base
    )
    return ModelLedger(name, evs, meta)
end

function ResilienceCore.derivation_events(
        model::EcosimModel;
        name::Symbol = :ecosim_model,
        note::AbstractString = ""
    )
    drift = norm(ecosim_rhs(model, model.initial_biomass, 0.0), Inf)
    witness = Dict{Symbol, Any}(
        :n_groups => length(model.names),
        :n_fleets => length(model.fleet_names),
        :baseline_drift_inf => drift,
        :min_vulnerability => minimum(model.vulnerabilities),
        :max_vulnerability => maximum(model.vulnerabilities)
    )
    summary_note = isempty(note) ?
        "Ecosim foraging-arena model ($(length(model.names)) groups, baseline drift = $(round(drift; sigdigits = 3)))" :
        String(note)
    ev = DerivationEvent(
        :derive, name;
        inputs = Symbol[:ecopath_balance],
        witness = witness,
        verification = :checked_runtime,
        error_bound = drift,
        note = summary_note
    )
    return DerivationEvent[ev]
end

function ResilienceCore.derivation_ledger(
        model::EcosimModel;
        name::Symbol = :ecosim_model,
        note::AbstractString = ""
    )
    evs = ResilienceCore.derivation_events(model; name, note)
    meta = Dict{Symbol, Any}(
        :source => :ecosim_model,
        :n_groups => length(model.names)
    )
    return ModelLedger(name, evs, meta)
end

function ResilienceCore.derivation_events(
        val::NaturalCapitalValuation;
        name::Symbol = :natural_capital_valuation,
        note::AbstractString = ""
    )
    witness = Dict{Symbol, Any}(
        :account => val.account_name,
        :schedule => val.schedule_name,
        :n_services => length(val.service_names),
        :total_npv => val.total_npv
    )
    summary_note = isempty(note) ?
        "Natural capital valuation (:$(val.account_name) under :$(val.schedule_name), total NPV = $(round(val.total_npv; digits = 4)))" :
        String(note)
    ev = DerivationEvent(
        :derive, name;
        inputs = Symbol[val.account_name, val.schedule_name],
        witness = witness,
        verification = :checked_runtime,
        error_bound = 0.0,
        note = summary_note
    )
    return DerivationEvent[ev]
end

function ResilienceCore.derivation_ledger(
        val::NaturalCapitalValuation;
        name::Symbol = :natural_capital_valuation,
        note::AbstractString = ""
    )
    evs = ResilienceCore.derivation_events(val; name, note)
    meta = Dict{Symbol, Any}(
        :source => :natural_capital_valuation,
        :account => val.account_name,
        :schedule => val.schedule_name
    )
    return ModelLedger(name, evs, meta)
end

end # module EcosystemEnergeticsResilienceCoreExt
