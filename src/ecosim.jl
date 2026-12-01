# Ecosim dynamic foraging-arena ecosystem simulation (Walters, Christensen & Pauly 1997;
# Walters et al. 2000; Christensen & Walters 2004; Walters & Christensen 2007).
#
# Foraging-arena consumption for trophic link (prey i -> predator j) with baseline flow
# Q0_ij = flows[i, j] and vulnerability multiplier v_ij >= 1:
#
#     Q_ij(B_i, B_j) = Q0_ij * v_ij * (B_i / B0_i) * (B_j / B0_j) / ((v_ij - 1) + B_j / B0_j)
#
# Algebraically identical to (a_ij * v'_ij * B_i * B_j) / (2 * v'_ij + a_ij * B_j) with
# v'_ij = v_ij * Q0_ij / B0_i and a_ij = 2 * v'_ij / ((v_ij - 1) * B0_j).
#
# Key invariants:
#   - Exact equilibrium: at B = B0, primary_forcing = 1, fleet_effort = 1,
#     ecosim_rhs(model, B0, 0.0) == biomass_accumulation (zero to < 1e-13 when BA == 0).
#   - v_ij -> 1+ recovers donor-controlled predation Q0_ij * (B_i / B0_i).
#   - v_ij -> Inf recovers Lotka-Volterra mass-action Q0_ij * (B_i / B0_i) * (B_j / B0_j).
#   - AD-safe for ForwardDiff.jacobian and ResilienceCore.linearise.

function _normalise_vulnerabilities(vulnerabilities, n::Int, Q0::Matrix{Float64})
    V = ones(Float64, n, n)
    if vulnerabilities isa Real
        vf = Float64(vulnerabilities)
        (isfinite(vf) && vf >= 1.0) ||
            throw(ArgumentError("vulnerability multiplier must be >= 1.0, got $vulnerabilities"))
        for i in 1:n, j in 1:n
            Q0[i, j] > 0.0 && (V[i, j] = vf)
        end
    elseif vulnerabilities isa AbstractMatrix{<:Real}
        size(vulnerabilities) == (n, n) ||
            throw(ArgumentError("vulnerabilities matrix has size $(size(vulnerabilities)), expected ($n, $n)"))
        for i in 1:n, j in 1:n
            vf = Float64(vulnerabilities[i, j])
            if Q0[i, j] > 0.0
                (isfinite(vf) && vf >= 1.0) ||
                    throw(ArgumentError("vulnerabilities[$i, $j] must be >= 1.0 for active link, got $vf"))
                V[i, j] = vf
            else
                (isfinite(vf) && vf >= 0.0) ||
                    throw(ArgumentError("vulnerabilities[$i, $j] must be finite and nonnegative, got $vf"))
                V[i, j] = max(1.0, vf)
            end
        end
    else
        throw(ArgumentError("vulnerabilities must be a Real >= 1 or an $n × $n matrix"))
    end
    return V
end

function _normalise_producer_rmax(rmax, n::Int)
    if rmax isa Real
        rf = Float64(rmax)
        (isfinite(rf) && rf > 1.0) ||
            throw(ArgumentError("producer_rmax must be > 1.0, got $rmax"))
        return fill(rf, n)
    elseif rmax isa AbstractVector{<:Real}
        length(rmax) == n ||
            throw(ArgumentError("producer_rmax has length $(length(rmax)), expected $n"))
        v = Float64.(rmax)
        all(x -> isfinite(x) && x > 1.0, v) ||
            throw(ArgumentError("all entries of producer_rmax must be > 1.0"))
        return v
    end
    return throw(ArgumentError("producer_rmax must be a Real > 1 or a length-$n vector"))
end

function _eval_primary_forcing(pf, t::Real, n::Int)
    if pf isa Real
        return fill(Float64(pf), n)
    elseif pf isa AbstractVector{<:Real}
        length(pf) == n ||
            throw(ArgumentError("primary_forcing vector has length $(length(pf)), expected $n"))
        return Float64.(pf)
    else
        val = pf(Float64(t))
        if val isa Real
            return fill(Float64(val), n)
        end
        length(val) == n ||
            throw(ArgumentError("primary_forcing(t) returned length $(length(val)), expected $n"))
        return Float64.(val)
    end
end

function _eval_fleet_effort(fe, t::Real, nf::Int)
    nf == 0 && return Float64[]
    if fe === nothing
        return ones(Float64, nf)
    elseif fe isa Real
        return fill(Float64(fe), nf)
    elseif fe isa AbstractVector{<:Real}
        length(fe) == nf ||
            throw(ArgumentError("fleet_effort vector has length $(length(fe)), expected $nf"))
        return Float64.(fe)
    else
        val = fe(Float64(t))
        if val isa Real
            return fill(Float64(val), nf)
        end
        length(val) == nf ||
            throw(ArgumentError("fleet_effort(t) returned length $(length(val)), expected $nf"))
        return Float64.(val)
    end
end

"""
    EcosimModel(balance::EcopathBalance; vulnerabilities = 2.0,
                primary_forcing = 1.0, fleet_effort = nothing,
                producer_rmax = 2.0)

Dynamic Ecosim foraging-arena food-web model calibrated directly from a mass-balanced
[`EcopathBalance`](@ref) (Walters et al. 1997, 2000; Walters & Christensen 2007).

Calibrates baseline foraging-arena vulnerability exchange rates `v'_ij = v_ij Q0_ij / B0_i`,
effective search/attack rates `a_ij = 2 v'_ij / ((v_ij - 1) B0_j)`, non-predation mortality
`M0_i`, baseline fishing mortality `F_if`, and detritus export rates so that the balanced
Ecopath state `B(0) = B*` is an exact equilibrium whenever `biomass_accumulation == 0`.

# Keyword Arguments
- `vulnerabilities`: scalar `v >= 1` or `n × n` matrix `V[prey, predator] >= 1` (`v -> 1`
  donor-controlled, `v -> ∞` Lotka–Volterra predator-controlled; default `2.0`).
- `primary_forcing`: scalar, length-`n` vector, or callable `f(t)` scaling primary
  production (default `1.0`).
- `fleet_effort`: `nothing` (baseline `1.0` per fleet), scalar, length-`n_fleets` vector, or
  callable `E(t)` scaling fishing mortality per fleet.
- `producer_rmax`: scalar `> 1` or length-`n` vector setting the maximum-to-baseline
  producer `P/B` saturation ratio (default `2.0`).
"""
struct EcosimModel{PF,FE}
    balance::EcopathBalance
    names::Vector{Symbol}
    roles::Vector{Symbol}
    fleet_names::Vector{Symbol}
    initial_biomass::Vector{Float64}
    baseline_flows::Matrix{Float64}
    diet_import::Vector{Float64}
    vulnerabilities::Matrix{Float64}
    vulnerability_rates::Matrix{Float64}
    attack_rates::Matrix{Float64}
    pb::Vector{Float64}
    ge::Vector{Float64}
    gs::Vector{Float64}
    other_mortality::Vector{Float64}
    fishing_mortality::Matrix{Float64}
    discard_rates::Matrix{Float64}
    migration_rates::Vector{Float64}
    detritus_fate::Matrix{Float64}
    discard_fate::Matrix{Float64}
    detritus_import::Vector{Float64}
    detritus_export_rates::Vector{Float64}
    detritus_transfer_rates::Matrix{Float64}
    producer_rmax::Vector{Float64}
    primary_forcing::PF
    fleet_effort::FE

    function EcosimModel(balance::EcopathBalance;
                         vulnerabilities=2.0,
                         primary_forcing=1.0,
                         fleet_effort=nothing,
                         producer_rmax=2.0)
        n = length(balance.names)
        nf = length(balance.model.fleet_names)
        B0 = copy(balance.biomass)
        all(>(0.0), B0) ||
            throw(MassBalanceError("EcosimModel requires strictly positive baseline biomass for all groups"))

        # Baseline trophic consumption matrix Q0[prey, predator] (living predators only).
        Q0 = zeros(Float64, n, n)
        diet_imp = zeros(Float64, n)
        for j in 1:n
            balance.roles[j] === :consumer || continue
            dsum = 0.0
            for i in 1:n
                dc = balance.model.diet[j, i]
                Q0[i, j] = balance.consumption[j] * dc
                dsum += dc
            end
            diet_imp[j] = balance.consumption[j] * max(0.0, 1.0 - dsum)
        end

        V = _normalise_vulnerabilities(vulnerabilities, n, Q0)
        v_prime = zeros(Float64, n, n)
        a_rate = zeros(Float64, n, n)
        for i in 1:n, j in 1:n
            if Q0[i, j] > 0.0
                vp = V[i, j] * Q0[i, j] / B0[i]
                v_prime[i, j] = vp
                a_rate[i, j] = V[i, j] == 1.0 ? Inf : 2.0 * vp / ((V[i, j] - 1.0) * B0[j])
            end
        end

        gs_vec = Float64[g.gs for g in balance.model.groups]
        mig_rates = Float64[balance.model.groups[i].net_migration / B0[i] for i in 1:n]
        disc_rates = zeros(Float64, n, nf)
        for i in 1:n, f in 1:nf
            disc_rates[i, f] = balance.model.discards[i, f] / B0[i]
        end

        det_exp_rates = zeros(Float64, n)
        det_tr_rates = zeros(Float64, n, n)
        for d in 1:n
            balance.roles[d] === :detritus || continue
            det_exp_rates[d] = balance.detritus_export[d] / B0[d]
            for d2 in 1:n
                balance.roles[d2] === :detritus || continue
                det_tr_rates[d, d2] = balance.flows[d, d2] / B0[d]
            end
        end

        rmax_vec = _normalise_producer_rmax(producer_rmax, n)

        # Validate forcing and fleet effort at t = 0.0.
        pf0 = _eval_primary_forcing(primary_forcing, 0.0, n)
        all(x -> isfinite(x) && x >= 0.0, pf0) ||
            throw(ArgumentError("primary_forcing must be finite and nonnegative"))
        fe_stored = fleet_effort === nothing ? ones(Float64, nf) : fleet_effort
        fe0 = _eval_fleet_effort(fe_stored, 0.0, nf)
        all(x -> isfinite(x) && x >= 0.0, fe0) ||
            throw(ArgumentError("fleet_effort must be finite and nonnegative"))

        return new{typeof(primary_forcing),typeof(fe_stored)}(balance,
                                                              copy(balance.names),
                                                              copy(balance.roles),
                                                              copy(balance.model.fleet_names),
                                                              B0,
                                                              Q0,
                                                              diet_imp,
                                                              V,
                                                              v_prime,
                                                              a_rate,
                                                              copy(balance.pb),
                                                              copy(balance.ge),
                                                              gs_vec,
                                                              copy(balance.other_mortality),
                                                              copy(balance.fishing_mortality),
                                                              disc_rates,
                                                              mig_rates,
                                                              copy(balance.model.detritus_fate),
                                                              copy(balance.model.discard_fate),
                                                              copy(balance.model.import_detritus),
                                                              det_exp_rates,
                                                              det_tr_rates,
                                                              rmax_vec,
                                                              primary_forcing,
                                                              fe_stored)
    end
end

"""
    ecosim_rhs(model::EcosimModel, B::AbstractVector, t::Real = 0.0;
               fleet_effort = nothing, primary_forcing = nothing) -> Vector

Evaluate the Ecosim biomass rate of change `dB/dt` at biomass vector `B` and time `t`.
Fully generic in `eltype(B)` so `ForwardDiff.jacobian` and `ResilienceCore.linearise` work
directly without finite differences.
"""
function ecosim_rhs(model::EcosimModel, B::AbstractVector{T}, t::Real=0.0;
                    fleet_effort=nothing, primary_forcing=nothing) where {T<:Real}
    n = length(model.names)
    length(B) == n ||
        throw(ArgumentError("biomass vector B has length $(length(B)), expected $n"))
    nf = length(model.fleet_names)
    RT = promote_type(T, Float64)
    dB = zeros(RT, n)

    pf = _eval_primary_forcing(primary_forcing === nothing ? model.primary_forcing :
                               primary_forcing, t, n)
    fe = _eval_fleet_effort(fleet_effort === nothing ? model.fleet_effort : fleet_effort,
                            t, nf)

    # Precompute total foraging-arena consumption Q_total[j] for consumers and predation losses.
    Q_total = zeros(RT, n)
    pred_loss = zeros(RT, n)
    for j in 1:n
        model.roles[j] === :consumer || continue
        rj = B[j] / model.initial_biomass[j]
        q_sum = model.diet_import[j] * rj
        for i in 1:n
            q0 = model.baseline_flows[i, j]
            q0 > 0.0 || continue
            ri = B[i] / model.initial_biomass[i]
            vij = model.vulnerabilities[i, j]
            qij = if vij == 1.0
                rj > zero(RT) ? q0 * ri : zero(RT)
            else
                q0 * vij * ri * rj / ((vij - 1.0) + rj)
            end
            q_sum += qij
            pred_loss[i] += qij
        end
        Q_total[j] = q_sum
    end

    # Living group derivatives (producers & consumers).
    for i in 1:n
        role = model.roles[i]
        role === :detritus && continue
        Bi = B[i]
        F_tot = 0.0
        for f in 1:nf
            F_tot += fe[f] * model.fishing_mortality[i, f]
        end
        gross_prod = if role === :producer
            ri = Bi / model.initial_biomass[i]
            rmax = model.producer_rmax[i]
            pf[i] * rmax * model.pb[i] * Bi / (1.0 + (rmax - 1.0) * ri)
        else
            model.ge[i] * Q_total[i]
        end
        dB[i] = gross_prod - pred_loss[i] -
                (model.other_mortality[i] + F_tot + model.migration_rates[i]) * Bi
    end

    # Detritus pool derivatives.
    for d in 1:n
        model.roles[d] === :detritus || continue
        inflow_d = RT(model.detritus_import[d])
        for i in 1:n
            if model.roles[i] !== :detritus
                frac = model.detritus_fate[i, d]
                if frac > 0.0
                    inflow_d += (model.other_mortality[i] * B[i] +
                                 model.gs[i] * Q_total[i]) * frac
                end
            else
                tr = model.detritus_transfer_rates[i, d]
                tr > 0.0 && (inflow_d += tr * B[i])
            end
            for f in 1:nf
                dr = model.discard_rates[i, f]
                df = model.discard_fate[f, d]
                (dr > 0.0 && df > 0.0) && (inflow_d += fe[f] * dr * B[i] * df)
            end
        end
        F_det = 0.0
        for f in 1:nf
            F_det += fe[f] * model.fishing_mortality[d, f]
        end
        tr_out = 0.0
        for d2 in 1:n
            tr_out += model.detritus_transfer_rates[d, d2]
        end
        outflow_d = pred_loss[d] +
                    (model.detritus_export_rates[d] + tr_out + F_det +
                     model.migration_rates[d]) * B[d]
        dB[d] = inflow_d - outflow_d
    end

    return dB
end

"""
    EcosimSimulation

Result of integrating an [`EcosimModel`](@ref) with [`simulate_ecosim`](@ref).

# Fields
- `model::EcosimModel`: simulated model.
- `times::Vector{Float64}`: time grid (`n_steps + 1` points).
- `biomass::Matrix{Float64}`: `(n_steps + 1) × n_groups` biomass trajectory.
- `catches::Matrix{Float64}`: `(n_steps + 1) × n_groups` instantaneous catch rate trajectory.
- `total_yield::Float64`: cumulative fisheries yield across all groups and fleets over `tspan`.
- `fleet_yields::Vector{Float64}`: cumulative yield per fleet.
- `group_yields::Vector{Float64}`: cumulative yield per functional group.
- `initial_biomass::Vector{Float64}`, `final_biomass::Vector{Float64}`: start and end biomass.
- `relative_biomass::Vector{Float64}`: `final_biomass ./ model.initial_biomass`.
- `collapsed_groups::Vector{Symbol}`: living groups whose final biomass fell below
  `collapse_fraction * model.initial_biomass`.
"""
struct EcosimSimulation
    model::EcosimModel
    times::Vector{Float64}
    biomass::Matrix{Float64}
    catches::Matrix{Float64}
    total_yield::Float64
    fleet_yields::Vector{Float64}
    group_yields::Vector{Float64}
    initial_biomass::Vector{Float64}
    final_biomass::Vector{Float64}
    relative_biomass::Vector{Float64}
    collapsed_groups::Vector{Symbol}
end

function _instantaneous_catches(model::EcosimModel, B::Vector{Float64}, t::Float64,
                                fleet_effort)
    n = length(model.names)
    nf = length(model.fleet_names)
    fe = _eval_fleet_effort(fleet_effort === nothing ? model.fleet_effort : fleet_effort,
                            t, nf)
    group_c = zeros(Float64, n)
    fleet_c = zeros(Float64, nf)
    for f in 1:nf
        ef = fe[f]
        for i in 1:n
            cif = ef * model.fishing_mortality[i, f] * B[i]
            group_c[i] += cif
            fleet_c[f] += cif
        end
    end
    return group_c, fleet_c
end

function _ecosim_cfl_substeps(model::EcosimModel, h::Float64; max_cfl::Float64=0.5)
    (isfinite(max_cfl) && max_cfl > 0.0) ||
        throw(ArgumentError("max_cfl must be positive and finite, got $max_cfl"))
    n = length(model.names)
    nf = length(model.fleet_names)
    max_rate = 0.0
    for i in 1:n
        role = model.roles[i]
        b0 = model.initial_biomass[i]
        pred_rate = 0.0
        for j in 1:n
            pred_rate += model.baseline_flows[i, j] / b0
        end
        fish_rate = 0.0
        for f in 1:nf
            fish_rate += model.fishing_mortality[i, f]
        end
        if role === :detritus
            tr_out = 0.0
            for d2 in 1:n
                tr_out += model.detritus_transfer_rates[i, d2]
            end
            det_rate = model.detritus_export_rates[i] + tr_out + pred_rate + fish_rate
            det_rate > max_rate && (max_rate = det_rate)
        else
            prod_rate = model.pb[i] * (role === :producer ? model.producer_rmax[i] : 1.0)
            loss_rate = model.other_mortality[i] + fish_rate + pred_rate
            r_i = max(prod_rate, loss_rate)
            r_i > max_rate && (max_rate = r_i)
        end
    end
    max_rate > 0.0 || return 1
    return max(1, ceil(Int, h * max_rate / max_cfl))
end

"""
    simulate_ecosim(model::EcosimModel; tspan = (0.0, 50.0), dt = 0.05,
                    B0 = nothing, fleet_schedule = nothing, primary_forcing = nothing,
                    collapse_fraction = 0.1, auto_substep = true, max_cfl = 0.5,
                    substeps = nothing) -> EcosimSimulation

Integrate `model` over `tspan` using built-in classic 4th-order Runge–Kutta (RK4) with
output step size `dt` (zero external ODE-solver dependency).

When `auto_substep = true` (default) and `substeps === nothing`, each outer interval `h` is
automatically subdivided into `n_sub = max(1, ceil(Int, h * max_rate / max_cfl))` internal
RK4 substeps based on the fastest living-group turnover/loss rate and detritus export/transfer
rate so stiff high-`P/B` food webs (such as marine phytoplankton) remain numerically stable
without changing the outer output grid `times`. Passing a positive integer `substeps`
overrides automatic substepping; setting `auto_substep = false` with `substeps = nothing`
runs one RK4 step per outer interval.

`fleet_schedule` overrides `model.fleet_effort` (scalar, length-`n_fleets` vector, or
callable `E(t)`), and `primary_forcing` overrides `model.primary_forcing`.
"""
function simulate_ecosim(model::EcosimModel;
                         tspan::Tuple{Real,Real}=(0.0, 50.0),
                         dt::Real=0.05,
                         B0::Union{Nothing,AbstractVector{<:Real}}=nothing,
                         fleet_schedule=nothing,
                         primary_forcing=nothing,
                         collapse_fraction::Real=0.1,
                         auto_substep::Bool=true,
                         max_cfl::Real=0.5,
                         substeps::Union{Nothing,Int}=nothing)
    t0, tf = Float64(tspan[1]), Float64(tspan[2])
    tf > t0 || throw(ArgumentError("tspan must satisfy t1 > t0, got $tspan"))
    dt_f = Float64(dt)
    (isfinite(dt_f) && dt_f > 0.0) || throw(ArgumentError("dt must be positive, got $dt"))
    (isfinite(collapse_fraction) && 0.0 <= collapse_fraction <= 1.0) ||
        throw(ArgumentError("collapse_fraction must lie in [0, 1], got $collapse_fraction"))
    max_cfl_f = Float64(max_cfl)
    (isfinite(max_cfl_f) && max_cfl_f > 0.0) ||
        throw(ArgumentError("max_cfl must be positive and finite, got $max_cfl"))
    if substeps !== nothing
        substeps >= 1 || throw(ArgumentError("substeps must be >= 1, got $substeps"))
    end

    n = length(model.names)
    nf = length(model.fleet_names)
    u = B0 === nothing ? copy(model.initial_biomass) : Float64.(B0)
    (length(u) == n && all(x -> isfinite(x) && x >= 0.0, u)) ||
        throw(ArgumentError("B0 must be a nonnegative finite vector of length $n"))

    n_steps = max(1, ceil(Int, (tf - t0) / dt_f))
    h = (tf - t0) / n_steps
    n_sub = if substeps !== nothing
        substeps
    elseif auto_substep
        _ecosim_cfl_substeps(model, h; max_cfl=max_cfl_f)
    else
        1
    end
    h_sub = h / n_sub

    times = Vector{Float64}(undef, n_steps + 1)
    B_mat = Matrix{Float64}(undef, n_steps + 1, n)
    C_mat = Matrix{Float64}(undef, n_steps + 1, n)
    fleet_yields = zeros(Float64, nf)
    group_yields = zeros(Float64, n)

    times[1] = t0
    B_mat[1, :] .= u
    gc_prev, fc_prev = _instantaneous_catches(model, u, t0, fleet_schedule)
    C_mat[1, :] .= gc_prev

    for step in 1:n_steps
        t_step_start = t0 + (step - 1) * h
        t_outer = t0 + step * h
        for sub in 1:n_sub
            t_sub = t_step_start + (sub - 1) * h_sub
            t_sub_next = sub == n_sub ? t_outer : t_step_start + sub * h_sub
            k1 = ecosim_rhs(model, u, t_sub; fleet_effort=fleet_schedule, primary_forcing)
            u2 = max.(0.0, u .+ (0.5 * h_sub) .* k1)
            k2 = ecosim_rhs(model, u2, t_sub + 0.5 * h_sub; fleet_effort=fleet_schedule,
                            primary_forcing)
            u3 = max.(0.0, u .+ (0.5 * h_sub) .* k2)
            k3 = ecosim_rhs(model, u3, t_sub + 0.5 * h_sub; fleet_effort=fleet_schedule,
                            primary_forcing)
            u4 = max.(0.0, u .+ h_sub .* k3)
            k4 = ecosim_rhs(model, u4, t_sub_next; fleet_effort=fleet_schedule,
                            primary_forcing)
            u = max.(0.0, u .+ (h_sub / 6.0) .* (k1 .+ 2.0 .* k2 .+ 2.0 .* k3 .+ k4))

            gc_cur, fc_cur = _instantaneous_catches(model, u, t_sub_next, fleet_schedule)
            for i in 1:n
                group_yields[i] += 0.5 * h_sub * (gc_prev[i] + gc_cur[i])
            end
            for f in 1:nf
                fleet_yields[f] += 0.5 * h_sub * (fc_prev[f] + fc_cur[f])
            end
            gc_prev, fc_prev = gc_cur, fc_cur
        end
        times[step + 1] = t_outer
        B_mat[step + 1, :] .= u
        C_mat[step + 1, :] .= gc_prev
    end

    rel_b = u ./ model.initial_biomass
    collapsed = Symbol[model.names[i]
                       for i in 1:n
                       if model.roles[i] !== :detritus &&
        rel_b[i] < Float64(collapse_fraction)]

    return EcosimSimulation(model, times, B_mat, C_mat, sum(group_yields), fleet_yields,
                            group_yields, copy(B_mat[1, :]), copy(u), rel_b, collapsed)
end
