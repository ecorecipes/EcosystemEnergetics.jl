# Ecopath steady-state mass-balance food-web modelling (Christensen & Pauly 1992;
# Pauly, Christensen & Walters 2000; Christensen & Walters 2004).
#
# Conventions:
#   - Diet matrix DC[j, i] = fraction of predator j's consumption drawn from prey i.
#     Row sums satisfy sum_i DC[j, i] <= 1; the remainder 1 - sum_i DC[j, i] is diet import.
#   - Flow matrix flows[i, j] = biomass/energy flow FROM compartment i TO compartment j.
#   - Predation mortality M2[i, j] = Q_j * DC[j, i] / B_i (mortality on prey i due to predator j).

const _VALID_GROUP_ROLES = (:producer, :consumer, :detritus)

"""
    EcopathGroup(name; role = :consumer, biomass = missing, pb = 0.0, qb = 0.0,
                 ee = missing, gs = (role === :consumer ? 0.2 : 0.0),
                 biomass_accumulation = 0.0, net_migration = 0.0)

Immutable specification of one functional group in an [`EcopathModel`](@ref) (Christensen &
Pauly 1992).

# Fields
- `name::Symbol`: unique functional group identifier.
- `role::Symbol`: `:producer`, `:consumer`, or `:detritus`.
- `biomass::Union{Float64,Missing}`: standing biomass `B_i` (e.g., `t km⁻²`), or `missing`
  to be solved from the linear mass-balance system.
- `pb::Float64`: production-to-biomass ratio `(P/B)_i` (`yr⁻¹`; `0.0` for detritus).
- `qb::Float64`: consumption-to-biomass ratio `(Q/B)_i` (`yr⁻¹`; `0.0` for producers and
  detritus).
- `ee::Union{Float64,Missing}`: ecotrophic efficiency `EE_i ∈ [0, 1]`, or `missing` to be
  solved from the mass-balance system.
- `gs::Float64`: unassimilated fraction of consumption `GS_i ∈ [0, 1)` routed to detritus
  (`0.0` for producers and detritus).
- `biomass_accumulation::Float64`: net biomass accumulation rate `BA_i` (`t km⁻² yr⁻¹`).
- `net_migration::Float64`: net emigration minus immigration `E_i` (`t km⁻² yr⁻¹`).
"""
struct EcopathGroup
    name::Symbol
    role::Symbol
    biomass::Union{Float64, Missing}
    pb::Float64
    qb::Float64
    ee::Union{Float64, Missing}
    gs::Float64
    biomass_accumulation::Float64
    net_migration::Float64

    function EcopathGroup(
            name::Union{Symbol, AbstractString};
            role::Symbol = :consumer,
            biomass::Union{Real, Missing} = missing,
            pb::Real = 0.0,
            qb::Real = 0.0,
            ee::Union{Real, Missing} = missing,
            gs::Real = (role === :consumer ? 0.2 : 0.0),
            biomass_accumulation::Real = 0.0,
            net_migration::Real = 0.0
        )
        role in _VALID_GROUP_ROLES ||
            throw(ArgumentError("group role must be one of $_VALID_GROUP_ROLES, got :$role"))
        b_val = ismissing(biomass) ? missing : Float64(biomass)
        if !ismissing(b_val) && (!isfinite(b_val) || b_val <= 0.0)
            throw(ArgumentError("group :$name biomass must be positive and finite, got $b_val"))
        end
        ee_val = ismissing(ee) ? missing : Float64(ee)
        if !ismissing(ee_val) && (!isfinite(ee_val) || ee_val < 0.0 || ee_val > 1.0)
            throw(ArgumentError("group :$name ecotrophic efficiency must lie in [0, 1], got $ee_val"))
        end
        pb_f = Float64(pb)
        qb_f = Float64(qb)
        gs_f = Float64(gs)
        ba_f = Float64(biomass_accumulation)
        em_f = Float64(net_migration)
        (
            isfinite(pb_f) && isfinite(qb_f) && isfinite(gs_f) &&
                isfinite(ba_f) && isfinite(em_f)
        ) ||
            throw(ArgumentError("group :$name rates must be finite"))
        if role === :producer
            pb_f > 0.0 ||
                throw(ArgumentError("producer :$name must have positive pb, got $pb_f"))
            qb_f == 0.0 ||
                throw(ArgumentError("producer :$name must have qb == 0, got $qb_f"))
            gs_f == 0.0 ||
                throw(ArgumentError("producer :$name must have gs == 0, got $gs_f"))
        elseif role === :consumer
            pb_f > 0.0 ||
                throw(ArgumentError("consumer :$name must have positive pb, got $pb_f"))
            qb_f > 0.0 ||
                throw(ArgumentError("consumer :$name must have positive qb, got $qb_f"))
            (0.0 <= gs_f < 1.0) ||
                throw(ArgumentError("consumer :$name gs must lie in [0, 1), got $gs_f"))
        else
            pb_f == 0.0 ||
                throw(ArgumentError("detritus :$name must have pb == 0, got $pb_f"))
            qb_f == 0.0 ||
                throw(ArgumentError("detritus :$name must have qb == 0, got $qb_f"))
            gs_f == 0.0 ||
                throw(ArgumentError("detritus :$name must have gs == 0, got $gs_f"))
        end
        return new(Symbol(name), role, b_val, pb_f, qb_f, ee_val, gs_f, ba_f, em_f)
    end
end

function _expand_fate_matrix(
        mat::Union{Nothing, AbstractMatrix{<:Real}}, n_rows::Int,
        n::Int, det_idx::Vector{Int}, living_rows::Bool,
        label::AbstractString
    )
    out = zeros(Float64, n_rows, n)
    if mat === nothing
        if !isempty(det_idx)
            d1 = first(det_idx)
            for r in 1:n_rows
                if living_rows && (r in det_idx)
                    continue
                end
                out[r, d1] = 1.0
            end
        end
        return out
    end
    m = Matrix{Float64}(mat)
    all(x -> isfinite(x) && x >= 0.0, m) ||
        throw(ArgumentError("$label entries must be finite and nonnegative"))
    if size(m) == (n_rows, n)
        for c in 1:n
            if !(c in det_idx) && any(>(0.0), view(m, :, c))
                throw(ArgumentError("$label has positive flow into non-detritus column $c"))
            end
        end
        out .= m
    elseif size(m) == (n_rows, length(det_idx))
        for (k, d) in enumerate(det_idx)
            out[:, d] .= m[:, k]
        end
    else
        throw(ArgumentError("$label has size $(size(m)), expected ($n_rows, $n) or ($n_rows, $(length(det_idx)))"))
    end
    for r in 1:n_rows
        rs = sum(view(out, r, :))
        rs <= 1.0 + 1.0e-12 ||
            throw(ArgumentError("$label row $r sums to $rs > 1"))
    end
    return out
end

function _normalise_catch_matrix(mat, n::Int, label::AbstractString)
    mat === nothing && return nothing
    if mat isa AbstractVector{<:Real}
        length(mat) == n ||
            throw(ArgumentError("$label has length $(length(mat)), expected $n"))
        m = reshape(Float64.(mat), n, 1)
    elseif mat isa AbstractMatrix{<:Real}
        size(mat, 1) == n ||
            throw(ArgumentError("$label has $(size(mat, 1)) rows, expected $n"))
        m = Matrix{Float64}(mat)
    else
        throw(ArgumentError("$label must be a vector or matrix of real numbers"))
    end
    all(x -> isfinite(x) && x >= 0.0, m) ||
        throw(ArgumentError("$label entries must be finite and nonnegative"))
    return m
end

"""
    EcopathModel(groups, diet; detritus_fate = nothing, landings = nothing,
                 discards = nothing, fleet_names = nothing,
                 import_detritus = nothing, discard_fate = nothing)

Immutable Ecopath food-web specification (Christensen & Pauly 1992; Pauly et al. 2000).

# Arguments
- `groups::AbstractVector{EcopathGroup}`: functional groups (`:producer`, `:consumer`,
  `:detritus`).
- `diet::AbstractMatrix{<:Real}`: `n × n` diet composition matrix where `diet[j, i] = DC_{ji}`
  is the fraction of predator `j`'s consumption drawn from prey `i`. Row sums must not
  exceed `1`; any shortfall `1 - ∑_i DC_{ji}` represents external diet import. Rows for
  `:producer` and `:detritus` groups must be zero.

# Keyword Arguments
- `detritus_fate`: `n × n` or `n × n_detritus` matrix giving the fraction of each group's
  non-predation mortality and unassimilated food routed to each detritus pool (default:
  `1.0` from every living group into the first detritus pool if present, `0.0` otherwise).
- `landings`: `n × n_fleets` matrix (or length-`n` vector for a single fleet) of fisheries
  landings (`t km⁻² yr⁻¹`).
- `discards`: `n × n_fleets` matrix (or length-`n` vector) of fisheries discards routed to
  detritus via `discard_fate`.
- `fleet_names`: fleet identifiers (default `[:fleet_1, ...]`).
- `import_detritus`: length-`n` vector of external detritus inflows (zero for living groups).
- `discard_fate`: `n_fleets × n` or `n_fleets × n_detritus` matrix routing fleet discards
  to detritus pools.
"""
struct EcopathModel
    groups::Vector{EcopathGroup}
    diet::Matrix{Float64}
    detritus_fate::Matrix{Float64}
    landings::Matrix{Float64}
    discards::Matrix{Float64}
    fleet_names::Vector{Symbol}
    import_detritus::Vector{Float64}
    discard_fate::Matrix{Float64}

    function EcopathModel(
            groups::AbstractVector{EcopathGroup},
            diet::AbstractMatrix{<:Real};
            detritus_fate::Union{Nothing, AbstractMatrix{<:Real}} = nothing,
            landings = nothing,
            discards = nothing,
            fleet_names::Union{Nothing, AbstractVector} = nothing,
            import_detritus::Union{Nothing, AbstractVector{<:Real}} = nothing,
            discard_fate::Union{Nothing, AbstractMatrix{<:Real}} = nothing
        )
        gs = collect(EcopathGroup, groups)
        n = length(gs)
        n >= 1 ||
            throw(ArgumentError("EcopathModel requires at least one functional group"))
        gnames = Symbol[g.name for g in gs]
        allunique(gnames) ||
            throw(ArgumentError("EcopathModel group names must be distinct: $gnames"))

        D = Matrix{Float64}(diet)
        size(D) == (n, n) ||
            throw(ArgumentError("diet matrix has size $(size(D)), expected ($n, $n)"))
        all(x -> isfinite(x) && x >= 0.0, D) ||
            throw(ArgumentError("diet matrix entries must be finite and nonnegative"))
        for j in 1:n
            rs = sum(view(D, j, :))
            if gs[j].role !== :consumer
                rs == 0.0 ||
                    throw(ArgumentError("non-consumer group :$(gs[j].name) must have zero diet row, got sum $rs"))
            else
                rs <= 1.0 + 1.0e-12 ||
                    throw(ArgumentError("consumer :$(gs[j].name) diet row sums to $rs > 1"))
            end
        end

        det_idx = Int[i for i in 1:n if gs[i].role === :detritus]
        dfate = _expand_fate_matrix(detritus_fate, n, n, det_idx, true, "detritus_fate")

        L_mat = _normalise_catch_matrix(landings, n, "landings")
        Disc_mat = _normalise_catch_matrix(discards, n, "discards")
        n_fleets = if L_mat !== nothing && Disc_mat !== nothing
            size(L_mat, 2) == size(Disc_mat, 2) ||
                throw(ArgumentError("landings has $(size(L_mat, 2)) fleets while discards has $(size(Disc_mat, 2))"))
            size(L_mat, 2)
        elseif L_mat !== nothing
            size(L_mat, 2)
        elseif Disc_mat !== nothing
            size(Disc_mat, 2)
        elseif fleet_names !== nothing
            length(fleet_names)
        else
            0
        end
        L_final = L_mat === nothing ? zeros(Float64, n, n_fleets) : L_mat
        Disc_final = Disc_mat === nothing ? zeros(Float64, n, n_fleets) : Disc_mat

        fnames = if fleet_names === nothing
            Symbol[Symbol(:fleet_, f) for f in 1:n_fleets]
        else
            length(fleet_names) == n_fleets ||
                throw(ArgumentError("fleet_names has length $(length(fleet_names)), expected $n_fleets"))
            fns = Symbol[Symbol(f) for f in fleet_names]
            allunique(fns) ||
                throw(ArgumentError("fleet_names must be distinct: $fns"))
            fns
        end

        imp_det = if import_detritus === nothing
            zeros(Float64, n)
        else
            length(import_detritus) == n ||
                throw(ArgumentError("import_detritus has length $(length(import_detritus)), expected $n"))
            v = Float64.(import_detritus)
            all(x -> isfinite(x) && x >= 0.0, v) ||
                throw(ArgumentError("import_detritus must be finite and nonnegative"))
            for i in 1:n
                if gs[i].role !== :detritus && v[i] > 0.0
                    throw(ArgumentError("import_detritus[$i] > 0 for non-detritus group :$(gs[i].name)"))
                end
            end
            v
        end

        discfate = _expand_fate_matrix(
            discard_fate, n_fleets, n, det_idx, false,
            "discard_fate"
        )

        return new(gs, D, dfate, L_final, Disc_final, fnames, imp_det, discfate)
    end
end

"""
    n_groups(model::EcopathModel) -> Int

Number of functional groups in `model`.
"""
n_groups(model::EcopathModel) = length(model.groups)

"""
    n_fleets(model::EcopathModel) -> Int

Number of fishing fleets in `model`.
"""
n_fleets(model::EcopathModel) = length(model.fleet_names)

"""
    group_names(model::EcopathModel) -> Vector{Symbol}

Return a copy of the functional group names in `model`.
"""
group_names(model::EcopathModel) = Symbol[g.name for g in model.groups]

"""
    EcopathBalance

Immutable steady-state mass-balanced solution returned by [`balance_ecopath`](@ref).

# Fields
- `model::EcopathModel`: originating Ecopath specification.
- `names::Vector{Symbol}`, `roles::Vector{Symbol}`: group names and ecological roles.
- `biomass::Vector{Float64}`: balanced standing biomass `B_i`.
- `pb::Vector{Float64}`, `qb::Vector{Float64}`: `(P/B)_i` and `(Q/B)_i`.
- `ee::Vector{Float64}`: ecotrophic efficiency `EE_i ∈ [0, 1]`.
- `ge::Vector{Float64}`: gross food conversion efficiency `P_i / Q_i` (`0` for non-consumers).
- `production::Vector{Float64}`, `consumption::Vector{Float64}`, `respiration::Vector{Float64}`:
  total production `P_i`, consumption `Q_i`, and respiration `R_i`.
- `flows::Matrix{Float64}`: `n × n` compartment flow matrix (`flows[i, j]` is flow from `i` to `j`).
- `inputs::Vector{Float64}`, `exports::Vector{Float64}`: external inputs and usable exports.
- `predation_mortality::Matrix{Float64}`: `M2[i, j]` mortality on prey `i` from predator `j`.
- `other_mortality::Vector{Float64}`: non-predation, non-fishing mortality `M0_i = (P/B)_i (1 - EE_i)`.
- `fishing_mortality::Matrix{Float64}`: `F[i, f] = (landings[i, f] + discards[i, f]) / B_i`.
- `detritus_inflow::Vector{Float64}`, `detritus_export::Vector{Float64}`: total detritus
  inflows and unconsumed burial/export per group (`0` for living groups).
"""
struct EcopathBalance
    model::EcopathModel
    names::Vector{Symbol}
    roles::Vector{Symbol}
    biomass::Vector{Float64}
    pb::Vector{Float64}
    qb::Vector{Float64}
    ee::Vector{Float64}
    ge::Vector{Float64}
    production::Vector{Float64}
    consumption::Vector{Float64}
    respiration::Vector{Float64}
    flows::Matrix{Float64}
    inputs::Vector{Float64}
    exports::Vector{Float64}
    predation_mortality::Matrix{Float64}
    other_mortality::Vector{Float64}
    fishing_mortality::Matrix{Float64}
    detritus_inflow::Vector{Float64}
    detritus_export::Vector{Float64}
end

"""
    balance_ecopath(model::EcopathModel; tol = 1e-9) -> EcopathBalance

Solve the exact Ecopath linear mass-balance system (Christensen & Pauly 1992):

```math
B_i (P/B)_i EE_i - \\sum_{j \\in L} B_j (Q/B)_j DC_{ji} = Y_i + E_i + BA_i
```

for any valid combination of missing biomasses `B_i` and missing ecotrophic efficiencies
`EE_i` across living functional groups, followed by detritus balance and thermodynamic
checks (`0 <= EE_i <= 1`, `GE_i = P_i / Q_i < 1`, `R_i = Q_i (1 - GS_i) - P_i >= 0`).

Throws [`MassBalanceError`](@ref) if the system is underdetermined, singular, yields
nonpositive biomass, or violates `EE_i <= 1` (for living or detritus pools), and
[`ThermodynamicError`](@ref) if any consumer has negative respiration or `GE_i >= 1`.
"""
function balance_ecopath(model::EcopathModel; tol::Real = 1.0e-9)
    tol_f = Float64(tol)
    tol_f > 0.0 || throw(ArgumentError("tol must be positive, got $tol"))

    gs = model.groups
    n = length(gs)
    nf = n_fleets(model)
    names = Symbol[g.name for g in gs]
    roles = Symbol[g.role for g in gs]
    pb = Float64[g.pb for g in gs]
    qb = Float64[g.qb for g in gs]
    gs_unassim = Float64[g.gs for g in gs]
    ba = Float64[g.biomass_accumulation for g in gs]
    em = Float64[g.net_migration for g in gs]
    Y_land = Float64[sum(view(model.landings, i, :)) for i in 1:n]
    Y_disc = Float64[sum(view(model.discards, i, :)) for i in 1:n]
    Y_tot = Y_land .+ Y_disc

    living_idx = Int[i for i in 1:n if roles[i] !== :detritus]
    det_idx = Int[i for i in 1:n if roles[i] === :detritus]
    n_liv = length(living_idx)

    # Check underdetermined living groups (both B and EE missing).
    both_missing = Symbol[
        names[i]
            for i in living_idx
            if ismissing(gs[i].biomass) && ismissing(gs[i].ee)
    ]
    isempty(both_missing) ||
        throw(
        MassBalanceError(
            "living groups missing both biomass and ecotrophic efficiency";
            groups = both_missing
        )
    )

    unknown_B = Int[i for i in living_idx if ismissing(gs[i].biomass)]
    unknown_EE = Int[i for i in living_idx if ismissing(gs[i].ee)]
    n_uB = length(unknown_B)
    n_uEE = length(unknown_EE)
    n_unk = n_uB + n_uEE

    col_B = Dict{Int, Int}(g => k for (k, g) in enumerate(unknown_B))
    col_EE = Dict{Int, Int}(g => n_uB + k for (k, g) in enumerate(unknown_EE))

    A = zeros(Float64, n_liv, n_unk)
    rhs = zeros(Float64, n_liv)

    for (r, i) in enumerate(living_idx)
        rhs[r] = Y_tot[i] + em[i] + ba[i]
        bi = gs[i].biomass
        eei = gs[i].ee
        if ismissing(bi)
            eei === missing &&
                throw(
                MassBalanceError(
                    "living group missing both biomass and ecotrophic efficiency";
                    groups = [names[i]]
                )
            )
            A[r, col_B[i]] += pb[i] * eei
        elseif ismissing(eei)
            A[r, col_EE[i]] += bi * pb[i]
        else
            rhs[r] -= bi * pb[i] * eei
        end
        for j in living_idx
            coeff = qb[j] * model.diet[j, i]
            coeff == 0.0 && continue
            bj = gs[j].biomass
            if ismissing(bj)
                A[r, col_B[j]] -= coeff
            else
                rhs[r] += bj * coeff
            end
        end
    end

    sol_x = if n_unk == 0
        max_res = n_liv == 0 ? 0.0 : maximum(abs, rhs)
        scale = max(1.0, norm(Y_tot) + norm(ba) + norm(em))
        max_res <= tol_f * scale ||
            throw(MassBalanceError("overdetermined Ecopath system is inconsistent (max residual = $max_res)"))
        Float64[]
    elseif n_unk == n_liv
        F = lu(A; check = false)
        issuccess(F) ||
            throw(MassBalanceError("Ecopath mass-balance matrix is singular"))
        F \ rhs
    else
        x_ls = A \ rhs
        res = norm(A * x_ls - rhs, Inf)
        res <= tol_f * max(1.0, norm(rhs, Inf)) ||
            throw(MassBalanceError("overdetermined Ecopath system failed consistency check (residual = $res)"))
        x_ls
    end

    B = zeros(Float64, n)
    EE = zeros(Float64, n)
    for i in living_idx
        bi = gs[i].biomass
        eei = gs[i].ee
        B[i] = ismissing(bi) ? sol_x[col_B[i]] : bi
        EE[i] = ismissing(eei) ? sol_x[col_EE[i]] : eei
    end

    bad_B = Symbol[names[i] for i in living_idx if !isfinite(B[i]) || B[i] <= 0.0]
    isempty(bad_B) ||
        throw(MassBalanceError("nonpositive or non-finite solved biomass"; groups = bad_B))

    bad_EE = Symbol[
        names[i]
            for i in living_idx
            if !isfinite(EE[i]) || EE[i] < -tol_f || EE[i] > 1.0 + tol_f
    ]
    isempty(bad_EE) ||
        throw(
        MassBalanceError(
            "ecotrophic efficiency outside [0, 1] (max EE = $(round(maximum(EE[living_idx]); digits = 4)))";
            groups = bad_EE
        )
    )
    for i in living_idx
        EE[i] = clamp(EE[i], 0.0, 1.0)
    end

    P = zeros(Float64, n)
    Q = zeros(Float64, n)
    GE = zeros(Float64, n)
    R = zeros(Float64, n)
    bad_thermo = Symbol[]
    for i in living_idx
        P[i] = B[i] * pb[i]
        Q[i] = B[i] * qb[i]
        if roles[i] === :consumer
            GE[i] = P[i] / Q[i]
            R_raw = Q[i] * (1.0 - gs_unassim[i]) - P[i]
            if GE[i] >= 1.0 - tol_f || R_raw < -tol_f * max(1.0, Q[i])
                push!(bad_thermo, names[i])
            end
            R[i] = max(0.0, R_raw)
        end
    end
    isempty(bad_thermo) ||
        throw(
        ThermodynamicError(
            "consumer violates thermodynamic bounds (GE >= 1 or negative respiration)";
            groups = bad_thermo
        )
    )

    # Detritus steady-state mass balance.
    det_inflow = zeros(Float64, n)
    det_export = zeros(Float64, n)
    n_det = length(det_idx)
    if n_det > 0
        raw_in = zeros(Float64, n_det)
        det_demand = zeros(Float64, n_det)
        for (kd, d) in enumerate(det_idx)
            inflow_d = model.import_detritus[d]
            for i in living_idx
                inflow_d += (P[i] * (1.0 - EE[i]) + gs_unassim[i] * Q[i]) *
                    model.detritus_fate[i, d]
            end
            for f in 1:nf, i in 1:n
                inflow_d += model.discards[i, f] * model.discard_fate[f, d]
            end
            raw_in[kd] = inflow_d
            cons_d = 0.0
            for j in living_idx
                cons_d += Q[j] * model.diet[j, d]
            end
            det_demand[kd] = cons_d + Y_tot[d] + em[d] + ba[d]
        end

        # Resolve optional detritus-to-detritus routing via (I - F_DD') * in = raw_in - F_DD' * demand.
        F_DD = Float64[
            model.detritus_fate[det_idx[a], det_idx[b]]
                for a in 1:n_det, b in 1:n_det
        ]
        M_det = Matrix{Float64}(I, n_det, n_det) - transpose(F_DD)
        F_lu = lu(M_det; check = false)
        issuccess(F_lu) ||
            throw(
            MassBalanceError(
                "detritus-to-detritus fate routing matrix is singular";
                groups = Symbol[names[d] for d in det_idx]
            )
        )
        total_det_in = F_lu \ (raw_in - transpose(F_DD) * det_demand)

        bad_det = Symbol[]
        for (kd, d) in enumerate(det_idx)
            din = total_det_in[kd]
            dem = det_demand[kd]
            if din < dem - tol_f * max(1.0, abs(din), abs(dem))
                push!(bad_det, names[d])
            end
            det_inflow[d] = max(0.0, din)
            EE[d] = det_inflow[d] > 0.0 ? clamp(dem / det_inflow[d], 0.0, 1.0) : 0.0
            surplus_d = max(0.0, det_inflow[d] - dem)
            routed_frac = sum(view(F_DD, kd, :))
            det_export[d] = surplus_d * max(0.0, 1.0 - routed_frac)
            bd = gs[d].biomass
            B[d] = ismissing(bd) ? (det_inflow[d] > 0.0 ? det_inflow[d] : 1.0) : bd
        end
        isempty(bad_det) ||
            throw(
            MassBalanceError(
                "detritus demand exceeds detritus inflow (EE_detritus > 1)";
                groups = bad_det
            )
        )
    end

    # Construct full balanced compartment flow network (flows[from, to], inputs, exports).
    flows = zeros(Float64, n, n)
    inputs = zeros(Float64, n)
    exports = zeros(Float64, n)

    # Trophic predation/grazing/detritivory flows: prey i -> predator j.
    for j in living_idx
        diet_sum = 0.0
        for i in 1:n
            fij = Q[j] * model.diet[j, i]
            flows[i, j] += fij
            diet_sum += model.diet[j, i]
        end
        if roles[j] === :producer
            inputs[j] += P[j]
        else
            # External diet import (if sum_i DC[j, i] < 1).
            inputs[j] += Q[j] * max(0.0, 1.0 - diet_sum)
        end
    end

    # Non-predation mortality and unassimilated food flows from living groups to detritus/export.
    for i in living_idx
        det_prod = P[i] * (1.0 - EE[i]) + gs_unassim[i] * Q[i]
        routed = 0.0
        for d in det_idx
            frac = model.detritus_fate[i, d]
            if frac > 0.0
                flows[i, d] += det_prod * frac
                routed += frac
            end
        end
        exports[i] += det_prod * max(0.0, 1.0 - routed)
    end

    # Fisheries landings (export) and discards (to detritus or export).
    for i in 1:n
        exports[i] += Y_land[i]
        for f in 1:nf
            disc_if = model.discards[i, f]
            disc_if == 0.0 && continue
            routed = 0.0
            for d in det_idx
                frac = model.discard_fate[f, d]
                if frac > 0.0
                    flows[i, d] += disc_if * frac
                    routed += frac
                end
            end
            exports[i] += disc_if * max(0.0, 1.0 - routed)
        end
        # Net migration + biomass accumulation (positive -> export, negative -> input).
        net_ext = em[i] + ba[i]
        if net_ext >= 0.0
            exports[i] += net_ext
        else
            inputs[i] += -net_ext
        end
    end

    # Detritus external inflows, detritus-to-detritus routing, and detritus export.
    for d in det_idx
        inputs[d] += model.import_detritus[d]
        exports[d] += det_export[d]
        surplus_d = max(
            0.0,
            det_inflow[d] - (sum(view(flows, d, :)) + Y_tot[d] + em[d] + ba[d])
        )
        for d2 in det_idx
            frac = model.detritus_fate[d, d2]
            if frac > 0.0
                flows[d, d2] += surplus_d * frac
            end
        end
    end

    # Mortality rate decomposition.
    M2 = zeros(Float64, n, n)
    M0 = zeros(Float64, n)
    F_mat = zeros(Float64, n, nf)
    for i in 1:n
        Bi = B[i]
        Bi > 0.0 || continue
        for j in living_idx
            M2[i, j] = (Q[j] * model.diet[j, i]) / Bi
        end
        if roles[i] !== :detritus
            M0[i] = pb[i] * (1.0 - EE[i])
        end
        for f in 1:nf
            F_mat[i, f] = (model.landings[i, f] + model.discards[i, f]) / Bi
        end
    end

    return EcopathBalance(
        model, names, roles, B, pb, qb, EE, GE, P, Q, R, flows, inputs,
        exports, M2, M0, F_mat, det_inflow, det_export
    )
end

function _require_biomass(g::EcopathGroup, context::AbstractString)::Float64
    b = g.biomass
    b === missing &&
        throw(MassBalanceError("$context requires numeric biomass"; groups = [g.name]))
    return b
end

# ------------------------------------------------------------------------------
# Solver-agnostic JuMP L1 Mass Rebalancer (when noisy empirical inputs violate EE <= 1)
# ------------------------------------------------------------------------------

"""
    EcopathRebalanceProgram

Solver-agnostic `JuMP.Model` bundle returned by [`rebalance_ecopath_program`](@ref) for
minimal L1 adjustment of an unbalanced [`EcopathModel`](@ref).

# Fields
- `ecopath::EcopathModel`: original unbalanced model.
- `model::JuMP.Model`: linear programme ready for `JuMP.set_optimizer` / `JuMP.optimize!`.
- `P_var::Dict{Int,JuMP.VariableRef}`: decision variables for living productions `P_i`.
- `Q_var::Dict{Int,JuMP.VariableRef}`: decision variables for consumer consumptions `Q_i`.
- `ee_max::Float64`: upper bound imposed on ecotrophic efficiencies.
- `min_respiration_fraction::Float64`: minimum fraction of consumption allocated to respiration.
"""
struct EcopathRebalanceProgram
    ecopath::EcopathModel
    model::JuMP.Model
    P_var::Dict{Int, JuMP.VariableRef}
    Q_var::Dict{Int, JuMP.VariableRef}
    ee_max::Float64
    min_respiration_fraction::Float64
end

"""
    EcopathRebalanceResult

Outcome of solving an [`EcopathRebalanceProgram`](@ref) with [`rebalance_ecopath`](@ref).

# Fields
- `balance::EcopathBalance`: resulting strictly mass-balanced Ecopath solution.
- `adjusted_model::EcopathModel`: updated Ecopath model with adjusted `pb` and `qb`.
- `objective_value::Float64`: optimal weighted L1 relative adjustment.
- `status::Symbol`: termination status (`:optimal` or solver status symbol).
- `pb_adjustments::Vector{Float64}`: relative changes `(pb_new - pb_old) / pb_old`.
- `qb_adjustments::Vector{Float64}`: relative changes `(qb_new - qb_old) / qb_old`.
"""
struct EcopathRebalanceResult
    balance::EcopathBalance
    adjusted_model::EcopathModel
    objective_value::Float64
    status::Symbol
    pb_adjustments::Vector{Float64}
    qb_adjustments::Vector{Float64}
end

"""
    rebalance_ecopath_program(model::EcopathModel; ee_max = 0.95,
                              min_respiration_fraction = 0.05,
                              pb_bounds = (0.25, 4.0), qb_bounds = (0.25, 4.0),
                              pb_weight = 1.0, qb_weight = 1.0) -> EcopathRebalanceProgram

Build a solver-agnostic `JuMP` linear programme minimising weighted relative L1 adjustments
to living production `P_i = B_i (P/B)_i` and consumer consumption `Q_i = B_i (Q/B)_i`:

```math
\\min_{P, Q, d^P, d^Q \\ge 0} \\; \\sum_{i \\in L} w_{P,i} \\frac{d^P_i}{P_{i,0}}
  + \\sum_{j \\in C} w_{Q,j} \\frac{d^Q_j}{Q_{j,0}}
```

subject to:
1. L1 epigraph bounds: `|P_i - P_{i,0}| <= d^P_i`, `|Q_j - Q_{j,0}| <= d^Q_j`;
2. Living mass balance: `∑_{j ∈ C} Q_j DC_{ji} + Y_i + E_i + BA_i <= ee_max * P_i`;
3. Thermodynamic respiration bound: `P_j <= (1 - GS_j - r_min) Q_j` for consumers `j`;
4. Detritus balance: `∑_{j ∈ C} Q_j DC_{jd} + Y_d + E_d + BA_d <= ee_max * det_in_d(P, Q)`.

Requires every living group in `model` to have a numeric `biomass`. Pass the returned
programme or `model` directly to [`rebalance_ecopath`](@ref) with any JuMP LP optimiser
(e.g. `HiGHS.Optimizer`).
"""
function rebalance_ecopath_program(
        model::EcopathModel;
        ee_max::Real = 0.95,
        min_respiration_fraction::Real = 0.05,
        pb_bounds::Tuple{Real, Real} = (0.25, 4.0),
        qb_bounds::Tuple{Real, Real} = (0.25, 4.0),
        pb_weight::Union{Real, AbstractVector{<:Real}} = 1.0,
        qb_weight::Union{Real, AbstractVector{<:Real}} = 1.0
    )
    ee_f = Float64(ee_max)
    rmin = Float64(min_respiration_fraction)
    (isfinite(ee_f) && 0.0 < ee_f <= 1.0) ||
        throw(ArgumentError("ee_max must lie in (0, 1], got $ee_max"))
    (isfinite(rmin) && 0.0 <= rmin < 1.0) ||
        throw(ArgumentError("min_respiration_fraction must lie in [0, 1), got $min_respiration_fraction"))
    (0.0 < pb_bounds[1] <= 1.0 <= pb_bounds[2]) ||
        throw(ArgumentError("pb_bounds must bracket 1.0 with positive lower bound, got $pb_bounds"))
    (0.0 < qb_bounds[1] <= 1.0 <= qb_bounds[2]) ||
        throw(ArgumentError("qb_bounds must bracket 1.0 with positive lower bound, got $qb_bounds"))

    gs = model.groups
    n = length(gs)
    nf = n_fleets(model)
    living_idx = Int[i for i in 1:n if gs[i].role !== :detritus]
    cons_idx = Int[i for i in 1:n if gs[i].role === :consumer]
    det_idx = Int[i for i in 1:n if gs[i].role === :detritus]

    missing_b = Symbol[gs[i].name for i in living_idx if ismissing(gs[i].biomass)]
    isempty(missing_b) ||
        throw(
        MassBalanceError(
            "rebalance_ecopath_program requires numeric biomass on all living groups";
            groups = missing_b
        )
    )

    wP = pb_weight isa Real ? fill(Float64(pb_weight), n) : Float64.(pb_weight)
    wQ = qb_weight isa Real ? fill(Float64(qb_weight), n) : Float64.(qb_weight)
    (length(wP) == n && all(>(0.0), wP)) ||
        throw(ArgumentError("pb_weight must be positive (scalar or length $n)"))
    (length(wQ) == n && all(>(0.0), wQ)) ||
        throw(ArgumentError("qb_weight must be positive (scalar or length $n)"))

    jm = JuMP.Model()
    P_var = Dict{Int, JuMP.VariableRef}()
    Q_var = Dict{Int, JuMP.VariableRef}()
    dP_var = Dict{Int, JuMP.VariableRef}()
    dQ_var = Dict{Int, JuMP.VariableRef}()

    P0 = zeros(Float64, n)
    Q0 = zeros(Float64, n)
    for i in living_idx
        Bi = _require_biomass(gs[i], "rebalance_ecopath_program")
        P0[i] = Bi * gs[i].pb
        P_var[i] = JuMP.@variable(
            jm, lower_bound = pb_bounds[1] * P0[i],
            upper_bound = pb_bounds[2] * P0[i],
            base_name = "P_$(gs[i].name)"
        )
        dP_var[i] = JuMP.@variable(jm, lower_bound = 0.0, base_name = "dP_$(gs[i].name)")
        JuMP.@constraint(jm, P_var[i] - P0[i] <= dP_var[i])
        JuMP.@constraint(jm, P0[i] - P_var[i] <= dP_var[i])
    end
    for j in cons_idx
        Bj = _require_biomass(gs[j], "rebalance_ecopath_program")
        Q0[j] = Bj * gs[j].qb
        Q_var[j] = JuMP.@variable(
            jm, lower_bound = qb_bounds[1] * Q0[j],
            upper_bound = qb_bounds[2] * Q0[j],
            base_name = "Q_$(gs[j].name)"
        )
        dQ_var[j] = JuMP.@variable(jm, lower_bound = 0.0, base_name = "dQ_$(gs[j].name)")
        JuMP.@constraint(jm, Q_var[j] - Q0[j] <= dQ_var[j])
        JuMP.@constraint(jm, Q0[j] - Q_var[j] <= dQ_var[j])
        # Thermodynamic respiration constraint: P_j <= (1 - GS_j - rmin) Q_j
        max_ge = 1.0 - gs[j].gs - rmin
        max_ge > 0.0 ||
            throw(
            ThermodynamicError(
                "consumer :$(gs[j].name) has 1 - gs - min_respiration_fraction <= 0";
                groups = [gs[j].name]
            )
        )
        JuMP.@constraint(jm, P_var[j] <= max_ge * Q_var[j])
    end

    Y_tot = Float64[
        sum(view(model.landings, i, :)) + sum(view(model.discards, i, :))
            for i in 1:n
    ]

    # Living group mass balance: pred_i + Y_i + E_i + BA_i <= ee_max * P_i
    pred_expr = Dict{Int, JuMP.AffExpr}()
    for i in living_idx
        pe = JuMP.AffExpr(0.0)
        for j in cons_idx
            dc = model.diet[j, i]
            dc > 0.0 && JuMP.add_to_expression!(pe, dc, Q_var[j])
        end
        pred_expr[i] = pe
        rhs_i = Y_tot[i] + gs[i].net_migration + gs[i].biomass_accumulation
        JuMP.@constraint(jm, pe + rhs_i <= ee_f * P_var[i])
        # Also ensure predation + external losses >= 0 (nonnegative EE)
        JuMP.@constraint(jm, pe + rhs_i >= 0.0)
    end

    # Detritus balance: det_demand_d <= ee_max * det_in_d
    # Non-predation mortality of living group i is P_i - (pred_i + Y_i + E_i + BA_i).
    for d in det_idx
        det_in_expr = JuMP.AffExpr(model.import_detritus[d])
        for f in 1:nf, i in 1:n
            det_in_expr.constant += model.discards[i, f] * model.discard_fate[f, d]
        end
        for i in living_idx
            frac = model.detritus_fate[i, d]
            frac == 0.0 && continue
            rhs_i = Y_tot[i] + gs[i].net_migration + gs[i].biomass_accumulation
            JuMP.add_to_expression!(det_in_expr, frac, P_var[i])
            JuMP.add_to_expression!(det_in_expr, -frac, pred_expr[i])
            det_in_expr.constant -= frac * rhs_i
            if gs[i].role === :consumer && gs[i].gs > 0.0
                JuMP.add_to_expression!(det_in_expr, frac * gs[i].gs, Q_var[i])
            end
        end
        det_dem_expr = JuMP.AffExpr(
            Y_tot[d] + gs[d].net_migration +
                gs[d].biomass_accumulation
        )
        for j in cons_idx
            dc = model.diet[j, d]
            dc > 0.0 && JuMP.add_to_expression!(det_dem_expr, dc, Q_var[j])
        end
        JuMP.@constraint(jm, det_dem_expr <= ee_f * det_in_expr)
    end

    obj = JuMP.AffExpr(0.0)
    for i in living_idx
        JuMP.add_to_expression!(obj, wP[i] / P0[i], dP_var[i])
    end
    for j in cons_idx
        JuMP.add_to_expression!(obj, wQ[j] / Q0[j], dQ_var[j])
    end
    JuMP.@objective(jm, Min, obj)

    return EcopathRebalanceProgram(model, jm, P_var, Q_var, ee_f, rmin)
end

"""
    rebalance_ecopath(model::EcopathModel; optimizer, silent = true, kwargs...) -> EcopathRebalanceResult
    rebalance_ecopath(prog::EcopathRebalanceProgram; optimizer, silent = true) -> EcopathRebalanceResult

Solve the solver-agnostic L1 mass-balancing LP built by [`rebalance_ecopath_program`](@ref)
using `optimizer` (for example `HiGHS.Optimizer`), update `(P/B)_i` and `(Q/B)_i`, and
return a strictly mass-balanced [`EcopathRebalanceResult`](@ref).
"""
function rebalance_ecopath(prog::EcopathRebalanceProgram; optimizer, silent::Bool = true)
    jm = prog.model
    JuMP.set_optimizer(jm, optimizer)
    silent && JuMP.set_silent(jm)
    JuMP.optimize!(jm)
    ts = JuMP.termination_status(jm)
    if ts != JuMP.OPTIMAL && ts != JuMP.LOCALLY_SOLVED
        throw(MassBalanceError("Ecopath L1 rebalancing LP did not reach optimality (status = $ts)"))
    end

    orig = prog.ecopath
    n = n_groups(orig)
    new_groups = Vector{EcopathGroup}(undef, n)
    pb_adj = zeros(Float64, n)
    qb_adj = zeros(Float64, n)

    for i in 1:n
        g = orig.groups[i]
        if g.role === :detritus
            new_groups[i] = g
        else
            Bi = _require_biomass(g, "rebalance_ecopath")
            P_opt = JuMP.value(prog.P_var[i])
            pb_new = P_opt / Bi
            pb_adj[i] = (pb_new - g.pb) / g.pb
            qb_new = if g.role === :consumer
                Q_opt = JuMP.value(prog.Q_var[i])
                qbn = Q_opt / Bi
                qb_adj[i] = (qbn - g.qb) / g.qb
                qbn
            else
                0.0
            end
            new_groups[i] = EcopathGroup(
                g.name; role = g.role, biomass = Bi, pb = pb_new,
                qb = qb_new, ee = missing, gs = g.gs,
                biomass_accumulation = g.biomass_accumulation,
                net_migration = g.net_migration
            )
        end
    end

    adj_model = EcopathModel(
        new_groups, orig.diet; detritus_fate = orig.detritus_fate,
        landings = orig.landings, discards = orig.discards,
        fleet_names = orig.fleet_names,
        import_detritus = orig.import_detritus,
        discard_fate = orig.discard_fate
    )
    bal = balance_ecopath(adj_model)
    status_sym = ts == JuMP.OPTIMAL ? :optimal : :locally_solved
    obj_raw = JuMP.objective_value(jm)
    obj_val = obj_raw isa Real ? Float64(obj_raw) :
        throw(MassBalanceError("expected scalar objective value from Ecopath L1 rebalancing LP"))
    return EcopathRebalanceResult(
        bal, adj_model, obj_val,
        status_sym, pb_adj, qb_adj
    )
end

function rebalance_ecopath(model::EcopathModel; optimizer, silent::Bool = true, kwargs...)
    prog = rebalance_ecopath_program(model; kwargs...)
    return rebalance_ecopath(prog; optimizer, silent)
end
