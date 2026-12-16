# Ecological Network Analysis (Ulanowicz 1986, 1995, 2004; Finn 1976;
# Ulanowicz & Puccia 1990; Latham 2006; Kones et al. 2009).
#
# Conventions:
#   - `flows[i, j]` is the directed biomass/energy flow FROM compartment i TO compartment j.
#   - External boundary nodes in the extended (n + 3) x (n + 3) Ulanowicz matrix:
#       0 -> imports (`inputs`), 1..n -> internal compartments,
#       n + 1 -> usable exports (`exports`), n + 2 -> respiration/dissipation (`respirations`).
#   - Information-theoretic indices use base-2 logarithms (`bits`) by default, matching
#     Ulanowicz (1986) and R `NetIndices::UncInd` / `AscInd`.

"""
    FlowNetwork(flows, inputs, exports, respirations; names = ..., living = trues(n))
    FlowNetwork(balance::EcopathBalance)

Immutable ecological compartment flow network for Ecological Network Analysis (ENA).

# Fields
- `names::Vector{Symbol}`: compartment identifiers.
- `flows::Matrix{Float64}`: `n × n` nonnegative internal flow matrix (`flows[i, j]` is the
  flow from compartment `i` to compartment `j`).
- `inputs::Vector{Float64}`: external imports `IN_i >= 0` into each compartment.
- `exports::Vector{Float64}`: usable exports `EX_i >= 0` leaving each compartment.
- `respirations::Vector{Float64}`: respiratory dissipations `R_i >= 0` leaving each
  compartment.
- `living::Vector{Bool}`: `true` for living compartments, `false` for non-living detritus
  pools (assigned trophic level `1.0`).
"""
struct FlowNetwork
    names::Vector{Symbol}
    flows::Matrix{Float64}
    inputs::Vector{Float64}
    exports::Vector{Float64}
    respirations::Vector{Float64}
    living::Vector{Bool}

    function FlowNetwork(
            flows::AbstractMatrix{<:Real},
            inputs::AbstractVector{<:Real},
            exports::AbstractVector{<:Real},
            respirations::AbstractVector{<:Real};
            names::Union{Nothing, AbstractVector} = nothing,
            living::Union{Nothing, AbstractVector{Bool}} = nothing
        )
        n = size(flows, 1)
        (n >= 1 && size(flows, 2) == n) ||
            throw(ArgumentError("flows must be a non-empty square matrix, got size $(size(flows))"))
        (length(inputs) == n && length(exports) == n && length(respirations) == n) ||
            throw(ArgumentError("inputs, exports, and respirations must all have length $n"))
        F = Matrix{Float64}(flows)
        IN = Float64.(inputs)
        EX = Float64.(exports)
        R = Float64.(respirations)
        all(x -> isfinite(x) && x >= 0.0, F) ||
            throw(ArgumentError("flows must be finite and nonnegative"))
        all(x -> isfinite(x) && x >= 0.0, IN) ||
            throw(ArgumentError("inputs must be finite and nonnegative"))
        all(x -> isfinite(x) && x >= 0.0, EX) ||
            throw(ArgumentError("exports must be finite and nonnegative"))
        all(x -> isfinite(x) && x >= 0.0, R) ||
            throw(ArgumentError("respirations must be finite and nonnegative"))

        nms = if names === nothing
            Symbol[Symbol(:comp_, i) for i in 1:n]
        else
            length(names) == n ||
                throw(ArgumentError("names has length $(length(names)), expected $n"))
            v = Symbol[Symbol(x) for x in names]
            allunique(v) || throw(ArgumentError("compartment names must be distinct: $v"))
            v
        end
        liv = if living === nothing
            trues(n)
        else
            length(living) == n ||
                throw(ArgumentError("living has length $(length(living)), expected $n"))
            collect(Bool, living)
        end
        return new(nms, F, IN, EX, R, collect(Bool, liv))
    end
end

function FlowNetwork(balance::EcopathBalance)
    liv = Bool[r !== :detritus for r in balance.roles]
    return FlowNetwork(
        balance.flows, balance.inputs, balance.exports, balance.respiration;
        names = balance.names, living = liv
    )
end

"""
    n_compartments(net::FlowNetwork) -> Int

Number of internal compartments in `net`.
"""
n_compartments(net::FlowNetwork) = length(net.names)

"""
    flow_balance_residuals(net::FlowNetwork) -> Vector{Float64}

Return the steady-state balance residual `inflow_i - outflow_i` for each compartment `i`,
where `inflow_i = inputs[i] + ∑_k flows[k, i]` and
`outflow_i = exports[i] + respirations[i] + ∑_k flows[i, k]`.
"""
function flow_balance_residuals(net::FlowNetwork)
    n = n_compartments(net)
    res = Vector{Float64}(undef, n)
    for i in 1:n
        in_i = net.inputs[i] + sum(view(net.flows, :, i))
        out_i = net.exports[i] + net.respirations[i] + sum(view(net.flows, i, :))
        res[i] = in_i - out_i
    end
    return res
end

"""
    is_balanced(net::FlowNetwork; atol = 1e-8) -> Bool

Return `true` when every compartment in `net` satisfies `|inflow_i - outflow_i| <= atol`.
"""
function is_balanced(net::FlowNetwork; atol::Real = 1.0e-8)
    return maximum(abs, flow_balance_residuals(net)) <= Float64(atol)
end

"""
    TrophicSummary

Fractional Lindeman trophic levels and omnivory indices returned by
[`trophic_levels`](@ref) (Levine 1980; Christensen & Pauly 1992; Kones et al. 2009).

# Fields
- `names::Vector{Symbol}`: compartment names.
- `trophic_level::Vector{Float64}`: fractional trophic level `TL_i >= 1`.
- `omnivory_index::Vector{Float64}`: diet trophic variance `OI_i = ∑_j P_{ij} (TL_j - (TL_i - 1))^2`.
- `diet_fractions::Matrix{Float64}`: row-normalised internal feeding matrix `P[pred, prey]`.
"""
struct TrophicSummary
    names::Vector{Symbol}
    trophic_level::Vector{Float64}
    omnivory_index::Vector{Float64}
    diet_fractions::Matrix{Float64}
end

"""
    trophic_levels(net::FlowNetwork) -> TrophicSummary
    trophic_levels(balance::EcopathBalance) -> TrophicSummary

Compute exact fractional Lindeman trophic levels and omnivory indices (Levine 1980;
Christensen & Pauly 1992; matching R `NetIndices::TrophInd`):

```math
TL_i = 1 + \\sum_{j=1}^{n} P_{ij} TL_j, \\qquad
OI_i = \\sum_{j=1}^{n} P_{ij} \\bigl(TL_j - (TL_i - 1)\\bigr)^2,
```

where `P_{ij} = flows[j, i] / ∑_k flows[k, i]` for living compartments with positive
internal inflow, and `P_{ij} = 0` (so `TL_i = 1`, `OI_i = 0`) for primary producers and
non-living detritus compartments.
"""
function trophic_levels(net::FlowNetwork)
    n = n_compartments(net)
    P = zeros(Float64, n, n)
    for j in 1:n
        net.living[j] || continue
        tot_in = sum(view(net.flows, :, j))
        tot_in > 0.0 || continue
        for i in 1:n
            P[j, i] = net.flows[i, j] / tot_in
        end
    end
    A = Matrix{Float64}(I, n, n) - P
    F = lu(A; check = false)
    issuccess(F) ||
        throw(MassBalanceError("trophic diet matrix (I - P) is singular; cannot resolve trophic levels"))
    tl = F \ ones(Float64, n)
    oi = zeros(Float64, n)
    for j in 1:n
        s = 0.0
        for i in 1:n
            pji = P[j, i]
            pji > 0.0 && (s += pji * (tl[i] - (tl[j] - 1.0))^2)
        end
        oi[j] = s
    end
    return TrophicSummary(copy(net.names), tl, oi, P)
end

trophic_levels(balance::EcopathBalance) = trophic_levels(FlowNetwork(balance))

"""
    LindemanSpine

Discrete canonical trophic aggregation (Lindeman spine; Ulanowicz 1986, 1995) returned by
[`lindeman_spine`](@ref).

# Fields
- `levels::Vector{Int}`: discrete integer trophic levels `1:m`.
- `canonical_matrix::Matrix{Float64}`: `m × n` Lindeman trophic transformation matrix
  `A[k, i]` giving the fraction of compartment `i`'s activity at discrete level `k`
  (columns sum to `1`, and `∑_k k * A[k, i] == TL_i`).
- `throughflow::Vector{Float64}`: aggregated throughflow at each discrete level `k`.
- `transfers::Vector{Float64}`: grazing/trophic transfer from level `k` to level `k + 1`
  (length `m - 1`).
- `exports::Vector{Float64}`: usable export from each discrete level `k`.
- `respirations::Vector{Float64}`: respiration from each discrete level `k`.
- `detritus_returns::Vector{Float64}`: flow returning from each discrete level `k` to
  detritus pools.
- `transfer_efficiencies::Vector{Float64}`: Lindeman trophic transfer efficiency
  `TE_k = transfers[k + 1] / transfers[k]` for consumer levels `k = 2, ..., m - 1`
  (and `transfers[1] / throughflow[1]` for level `1`).
"""
struct LindemanSpine
    levels::Vector{Int}
    canonical_matrix::Matrix{Float64}
    throughflow::Vector{Float64}
    transfers::Vector{Float64}
    exports::Vector{Float64}
    respirations::Vector{Float64}
    detritus_returns::Vector{Float64}
    transfer_efficiencies::Vector{Float64}
end

"""
    lindeman_spine(net::FlowNetwork; max_levels = 12, tol = 1e-10) -> LindemanSpine
    lindeman_spine(balance::EcopathBalance; kwargs...) -> LindemanSpine

Construct the Ulanowicz (1986, 1995) canonical Lindeman spine aggregating a food web into
discrete trophic levels `I, II, ..., m` so that every compartment's activity distribution
satisfies `∑_k A[k, i] = 1` and `∑_k k * A[k, i] = TL_i`.
"""
function lindeman_spine(net::FlowNetwork; max_levels::Integer = 12, tol::Real = 1.0e-10)
    max_levels >= 1 || throw(ArgumentError("max_levels must be >= 1, got $max_levels"))
    n = n_compartments(net)
    ts = trophic_levels(net)
    P = ts.diet_fractions
    T_i = Float64[
        max(
            net.inputs[i] + sum(view(net.flows, :, i)),
            net.exports[i] + net.respirations[i] + sum(view(net.flows, i, :))
        )
            for i in 1:n
    ]

    # Basal level-1 indicator: primary producers (zero internal feeding) and detritus.
    v = zeros(Float64, n)
    for i in 1:n
        if !net.living[i] || sum(view(P, i, :)) == 0.0
            v[i] = 1.0
        end
    end

    rows = Vector{Vector{Float64}}()
    push!(rows, copy(v))
    for _ in 2:max_levels
        v_next = P * v
        maximum(abs, v_next) <= Float64(tol) && break
        push!(rows, v_next)
        v = v_next
    end
    m = length(rows)
    A = Matrix{Float64}(undef, m, n)
    for k in 1:m
        A[k, :] .= rows[k]
    end
    # Ensure exact column normalisation if truncated at max_levels.
    for i in 1:n
        cs = sum(view(A, :, i))
        if cs > 0.0 && abs(cs - 1.0) > 1.0e-14
            A[:, i] ./= cs
        end
    end

    tf = Vector{Float64}(A * T_i)
    ex = Vector{Float64}(A * net.exports)
    resp = Vector{Float64}(A * net.respirations)
    det_ret = zeros(Float64, m)
    for i in 1:n
        to_det = 0.0
        for d in 1:n
            net.living[d] && continue
            to_det += net.flows[i, d]
        end
        for k in 1:m
            det_ret[k] += A[k, i] * to_det
        end
    end

    # Grazing/trophic transfers from level k to level k + 1:
    # sum_{i, j in living} A[k, i] * flows[i, j]
    transfers = zeros(Float64, max(0, m - 1))
    for k in 1:(m - 1)
        tr_k = 0.0
        for j in 1:n
            net.living[j] || continue
            for i in 1:n
                tr_k += A[k, i] * net.flows[i, j]
            end
        end
        transfers[k] = tr_k
    end

    te = zeros(Float64, max(0, m - 1))
    if m >= 2
        te[1] = tf[1] > 0.0 ? transfers[1] / tf[1] : 0.0
        for k in 2:(m - 1)
            te[k] = transfers[k - 1] > 0.0 ? transfers[k] / transfers[k - 1] : 0.0
        end
    end

    return LindemanSpine(collect(1:m), A, tf, transfers, ex, resp, det_ret, te)
end

function lindeman_spine(balance::EcopathBalance; kwargs...)
    return lindeman_spine(FlowNetwork(balance); kwargs...)
end

"""
    ENAMetrics

Comprehensive Ecological Network Analysis metrics returned by [`ena_metrics`](@ref)
(Ulanowicz 1986, 2004; Finn 1976; Latham 2006; Kones et al. 2009).

# Fields
- `names::Vector{Symbol}`: compartment names.
- `throughflow::Vector{Float64}`: compartment throughflows `T_i`.
- `total_throughflow::Float64`: Finn Total System Throughflow `TST = ∑_i T_i` (`NetIndices::GenInd\$TST`).
- `total_throughput::Float64`: Ulanowicz Total System Throughput `T..` including boundary flows (`NetIndices::GenInd\$T..`).
- `leontief_matrix::Matrix{Float64}`: transitive closure matrix `N = (I - G)⁻¹` where `G[i, j] = F[i, j] / T_i`.
- `cycling_efficiencies::Vector{Float64}`: compartment cycling efficiencies `RE_i = 1 - 1 / N_{ii}`.
- `cycled_throughflow::Float64`: `TST_c = ∑_i T_i RE_i`.
- `straight_throughflow::Float64`: `TST_s = TST - TST_c`.
- `finn_cycling_index::Float64`: `FCI = TST_c / TST` (Finn 1976).
- `finn_cycling_index_throughput::Float64`: `FCI_b = TST_c / T..`.
- `average_path_length::Float64`: `APL = TST / ∑_i IN_i`.
- `log_base::Float64`: logarithm base for information indices (`2.0` = bits).
- `ami::Float64`: Average Mutual Information (`A / T..`).
- `ascendency::Float64`: Ulanowicz system ascendency `A`.
- `capacity::Float64`: development capacity `C`.
- `overhead::Float64`: system overhead `Φ = C - A`.
- `relative_ascendency::Float64`: `A / C ∈ [0, 1]`.
- `internal_ascendency::Float64`, `internal_capacity::Float64`, `internal_overhead::Float64`:
  internal-flow component of `(A, C, Φ)`.
- `import_ascendency::Float64`, `export_ascendency::Float64`, `dissipation_ascendency::Float64`:
  boundary contributions to ascendency.
- `connectance::Float64`: internal link connectance `L_int / (n (n - 1))` (for `n > 1`).
- `link_density::Float64`: total links (internal + boundary) per compartment `L_tot / n`.
- `trophic::TrophicSummary`: fractional trophic levels and omnivory indices.
- `lindeman::LindemanSpine`: canonical discrete trophic aggregation.
"""
struct ENAMetrics
    names::Vector{Symbol}
    throughflow::Vector{Float64}
    total_throughflow::Float64
    total_throughput::Float64
    leontief_matrix::Matrix{Float64}
    cycling_efficiencies::Vector{Float64}
    cycled_throughflow::Float64
    straight_throughflow::Float64
    finn_cycling_index::Float64
    finn_cycling_index_throughput::Float64
    average_path_length::Float64
    log_base::Float64
    ami::Float64
    ascendency::Float64
    capacity::Float64
    overhead::Float64
    relative_ascendency::Float64
    internal_ascendency::Float64
    internal_capacity::Float64
    internal_overhead::Float64
    import_ascendency::Float64
    export_ascendency::Float64
    dissipation_ascendency::Float64
    connectance::Float64
    link_density::Float64
    trophic::TrophicSummary
    lindeman::LindemanSpine
end

"""
    ena_metrics(net::FlowNetwork; base = 2.0) -> ENAMetrics
    ena_metrics(balance::EcopathBalance; base = 2.0) -> ENAMetrics

Compute Ulanowicz (1986, 2004) and Finn (1976) Ecological Network Analysis metrics on `net`:
Total System Throughflow (`TST`), Total System Throughput (`T..`), Finn Cycling Index
(`FCI`), Average Path Length (`APL`), Average Mutual Information (`AMI`), Ascendency (`A`),
Development Capacity (`C`), Overhead (`Φ = C - A`), Relative Ascendency (`A / C`),
trophic levels, and the canonical Lindeman spine.

With the default `base = 2.0` (bits), all quantities match R `NetIndices` (`GenInd`,
`UncInd`, `AscInd`, `PathInd`, `TrophInd`).
"""
function ena_metrics(net::FlowNetwork; base::Real = 2.0)
    b_f = Float64(base)
    (isfinite(b_f) && b_f > 1.0) ||
        throw(ArgumentError("logarithm base must be > 1, got $base"))
    inv_logb = 1.0 / log(b_f)

    n = n_compartments(net)
    F = net.flows
    IN = net.inputs
    EX = net.exports
    R = net.respirations

    # Compartment throughflows T_i (inflow = outflow when balanced; max handles slight imbalance).
    T_i = Vector{Float64}(undef, n)
    for i in 1:n
        in_i = IN[i] + sum(view(F, :, i))
        out_i = EX[i] + R[i] + sum(view(F, i, :))
        T_i[i] = max(in_i, out_i)
    end
    TST = sum(T_i)

    # Extended (n + 3) x (n + 3) Ulanowicz flow matrix:
    # idx 1 = Import, 2..n+1 = internal compartments, n+2 = Export, n+3 = Dissipation.
    m = n + 3
    E = zeros(Float64, m, m)
    for i in 1:n
        E[1, i + 1] = IN[i]
        E[i + 1, n + 2] = EX[i]
        E[i + 1, n + 3] = R[i]
        for j in 1:n
            E[i + 1, j + 1] = F[i, j]
        end
    end

    Tdot = sum(E)
    Tdot > 0.0 ||
        throw(MassBalanceError("FlowNetwork has zero total throughput"))

    row_sums = Float64[sum(view(E, i, :)) for i in 1:m]
    col_sums = Float64[sum(view(E, :, j)) for j in 1:m]

    A_tot = 0.0
    C_tot = 0.0
    A_int = 0.0
    C_int = 0.0
    A_imp = 0.0
    A_exp = 0.0
    A_dis = 0.0

    for i in 1:m, j in 1:m
        tij = E[i, j]
        tij > 0.0 || continue
        a_term = tij * log((tij * Tdot) / (row_sums[i] * col_sums[j])) * inv_logb
        c_term = -tij * log(tij / Tdot) * inv_logb
        A_tot += a_term
        C_tot += c_term
        if 2 <= i <= n + 1 && 2 <= j <= n + 1
            A_int += a_term
            C_int += c_term
        elseif i == 1 && 2 <= j <= n + 1
            A_imp += a_term
        elseif 2 <= i <= n + 1 && j == n + 2
            A_exp += a_term
        elseif 2 <= i <= n + 1 && j == n + 3
            A_dis += a_term
        end
    end

    Phi_tot = C_tot - A_tot
    Phi_int = C_int - A_int
    ami = A_tot / Tdot
    ac_ratio = C_tot > 0.0 ? A_tot / C_tot : 0.0

    # Leontief / transitive closure matrix N = (I - G)^(-1) and Finn Cycling Index.
    G = zeros(Float64, n, n)
    for i in 1:n
        T_i[i] > 0.0 || continue
        for j in 1:n
            G[i, j] = F[i, j] / T_i[i]
        end
    end
    IG = Matrix{Float64}(I, n, n) - G
    F_lu = lu(IG; check = false)
    issuccess(F_lu) ||
        throw(MassBalanceError("Leontief matrix (I - G) is singular; network has a closed lossless cycle"))
    N_mat = inv(F_lu)
    RE = Float64[N_mat[i, i] > 0.0 ? 1.0 - 1.0 / N_mat[i, i] : 0.0 for i in 1:n]
    TSTC = dot(T_i, RE)
    TSTS = TST - TSTC
    FCI = TST > 0.0 ? TSTC / TST : 0.0
    FCIb = TSTC / Tdot
    sum_IN = sum(IN)
    APL = sum_IN > 0.0 ? TST / sum_IN : 0.0

    # Topology: internal connectance (excluding self-loops) and total link density.
    n_int_links = count(>(0.0), F)
    n_tot_links = count(>(0.0), E)
    connectance = n > 1 ? n_int_links / (n * (n - 1)) : 0.0
    link_density = n_tot_links / n

    trophic = trophic_levels(net)
    spine = lindeman_spine(net)

    return ENAMetrics(
        copy(net.names), T_i, TST, Tdot, N_mat, RE, TSTC, TSTS, FCI, FCIb,
        APL, b_f, ami, A_tot, C_tot, Phi_tot, ac_ratio, A_int, C_int,
        Phi_int, A_imp, A_exp, A_dis, connectance, link_density, trophic,
        spine
    )
end

function ena_metrics(balance::EcopathBalance; base::Real = 2.0)
    return ena_metrics(FlowNetwork(balance); base)
end

"""
    MixedTrophicImpact

Direct and total (direct + indirect) mixed trophic impact matrices returned by
[`mixed_trophic_impact`](@ref) (Ulanowicz & Puccia 1990).

Entry `[i, j]` is the net effect of a small increase in impacting compartment `i` on
impacted compartment `j`.

# Fields
- `names::Vector{Symbol}`: compartment names.
- `direct_impact::Matrix{Float64}`: direct net impact matrix `Q` with `Q[i, j] = g[i, j] - f[j, i]`.
- `total_impact::Matrix{Float64}`: cumulative mixed trophic impact `MTI = (I - Q)⁻¹ - I`.
- `positive_matrix::Matrix{Float64}`: diet/donor fractional matrix `g[i, j] = flows[i, j] / T_j`.
- `negative_matrix::Matrix{Float64}`: consumer/host output fraction `f[j, i] = flows[j, i] / (T_j - R_j)`.
"""
struct MixedTrophicImpact
    names::Vector{Symbol}
    direct_impact::Matrix{Float64}
    total_impact::Matrix{Float64}
    positive_matrix::Matrix{Float64}
    negative_matrix::Matrix{Float64}
end

"""
    mixed_trophic_impact(net::FlowNetwork; detritus_negative_feedback = true) -> MixedTrophicImpact
    mixed_trophic_impact(balance::EcopathBalance; detritus_negative_feedback = true) -> MixedTrophicImpact

Compute the Ulanowicz & Puccia (1990) Mixed Trophic Impact (MTI) matrix:

```math
q_{ij} = g_{ij} - f_{ji}, \\qquad \\mathrm{MTI} = (I - Q)^{-1} - I,
```

where:
- `g[i, j] = flows[i, j] / T_j` is the positive donor effect of `i` on `j` (fraction of `j`'s
  total inflow arriving from `i`), and
- `f[j, i] = flows[j, i] / (T_j - R_j)` is the negative consumer effect of `i` on `j`
  (fraction of `j`'s net non-respired production consumed by `i`).

Set `detritus_negative_feedback = false` to suppress negative predator-on-detritus impacts
(`f[d, i] = 0` for non-living compartments `d`), matching the Ecopath-with-Ecosim convention.
"""
function mixed_trophic_impact(net::FlowNetwork; detritus_negative_feedback::Bool = true)
    n = n_compartments(net)
    F = net.flows
    T_in = Float64[net.inputs[i] + sum(view(F, :, i)) for i in 1:n]
    T_net = Float64[net.exports[i] + sum(view(F, i, :)) for i in 1:n]

    G_pos = zeros(Float64, n, n)
    F_neg = zeros(Float64, n, n) # F_neg[j, i] = fraction of j's net production taken by i
    Q = zeros(Float64, n, n)

    for i in 1:n, j in 1:n
        g_ij = T_in[j] > 0.0 ? F[i, j] / T_in[j] : 0.0
        f_ji = if (!detritus_negative_feedback && !net.living[j]) || T_net[j] <= 0.0
            0.0
        else
            F[j, i] / T_net[j]
        end
        G_pos[i, j] = g_ij
        F_neg[j, i] = f_ji
        Q[i, j] = g_ij - f_ji
    end

    IQ = Matrix{Float64}(I, n, n) - Q
    F_lu = lu(IQ; check = false)
    issuccess(F_lu) ||
        throw(MassBalanceError("mixed trophic impact matrix (I - Q) is singular"))
    M = inv(F_lu) - Matrix{Float64}(I, n, n)
    return MixedTrophicImpact(copy(net.names), Q, M, G_pos, F_neg)
end

function mixed_trophic_impact(
        balance::EcopathBalance;
        detritus_negative_feedback::Bool = true
    )
    return mixed_trophic_impact(FlowNetwork(balance); detritus_negative_feedback)
end

# ------------------------------------------------------------------------------
# Thermodynamic Efficiency Guard & ODE -> FlowNetwork Construction
# ------------------------------------------------------------------------------

"""
    ThermodynamicAudit

Result of [`check_thermodynamic_efficiency`](@ref), verifying that per-compartment
assimilation or gross conversion efficiencies satisfy `0 <= e_i <= 1`.

# Fields
- `valid::Bool`: `true` when every compartment satisfies `0 <= e_i <= 1 + atol` and is finite.
- `names::Vector{Symbol}`: compartment names.
- `efficiencies::Vector{Float64}`: evaluated conversion efficiencies `e_i`.
- `violations::Vector{Symbol}`: names of compartments violating thermodynamic bounds.
- `max_efficiency::Float64`: maximum finite efficiency across compartments (`0.0` if empty,
  `Inf` if any compartment has positive gain with zero uptake).
"""
struct ThermodynamicAudit
    valid::Bool
    names::Vector{Symbol}
    efficiencies::Vector{Float64}
    violations::Vector{Symbol}
    max_efficiency::Float64
end

function _normalize_compartment_names(names, n::Int)
    if names === nothing
        return Symbol[Symbol(:comp_, i) for i in 1:n]
    end
    length(names) == n ||
        throw(ArgumentError("names has length $(length(names)), expected $n"))
    v = Symbol[Symbol(x) for x in names]
    allunique(v) || throw(ArgumentError("compartment names must be distinct: $v"))
    return v
end

"""
    check_thermodynamic_efficiency(efficiencies; names = nothing, atol = 1e-12) -> ThermodynamicAudit
    check_thermodynamic_efficiency(gains, uptakes; names = nothing, atol = 1e-12) -> ThermodynamicAudit

Verify that assimilation or gross conversion efficiencies satisfy the second-law bound
`0 <= e_i <= 1 + atol` for every compartment.

When `gains` and `uptakes` are supplied (for example per-capita conversion rates `g_i` and
resource uptake rates `c_i`, or steady-state biomass production and consumption fluxes), each
efficiency is computed as `e_i = gains[i] / uptakes[i]` (with `0 / 0 -> 0.0` and
`positive / 0 -> Inf`). Violations are collected in `audit.violations` without throwing.
"""
function check_thermodynamic_efficiency(
        efficiencies::AbstractVector{<:Real};
        names::Union{Nothing, AbstractVector} = nothing,
        atol::Real = 1.0e-12,
    )
    n = length(efficiencies)
    n >= 1 || throw(ArgumentError("efficiencies must be non-empty"))
    tol = Float64(atol)
    (isfinite(tol) && tol >= 0.0) || throw(ArgumentError("atol must be finite and nonnegative"))
    nms = _normalize_compartment_names(names, n)
    eff = Float64.(efficiencies)
    violations = Symbol[]
    max_e = -Inf
    for i in 1:n
        ei = eff[i]
        if !isfinite(ei) || ei < -tol || ei > 1.0 + tol
            push!(violations, nms[i])
        end
        if ei > max_e || isnan(ei)
            max_e = ei
        end
    end
    if max_e == -Inf
        max_e = 0.0
    end
    return ThermodynamicAudit(isempty(violations), nms, eff, violations, max_e)
end

function check_thermodynamic_efficiency(
        gains::AbstractVector{<:Real},
        uptakes::AbstractVector{<:Real};
        names::Union{Nothing, AbstractVector} = nothing,
        atol::Real = 1.0e-12,
    )
    n = length(gains)
    (n >= 1 && length(uptakes) == n) ||
        throw(ArgumentError("gains and uptakes must be non-empty vectors of equal length"))
    tol = Float64(atol)
    (isfinite(tol) && tol >= 0.0) || throw(ArgumentError("atol must be finite and nonnegative"))
    eff = Vector{Float64}(undef, n)
    for i in 1:n
        g = Float64(gains[i])
        c = Float64(uptakes[i])
        if !isfinite(g) || !isfinite(c)
            eff[i] = NaN
        elseif c < -tol || g < -tol
            eff[i] = -1.0
        elseif c <= tol
            eff[i] = g <= tol ? 0.0 : Inf
        else
            eff[i] = g / c
        end
    end
    return check_thermodynamic_efficiency(eff; names = names, atol = tol)
end

function _clamp_nonnegative_array!(
        dest::AbstractArray{Float64},
        src::AbstractArray{<:Real},
        label::AbstractString,
        tol::Float64,
    )
    for idx in eachindex(dest, src)
        v = Float64(src[idx])
        isfinite(v) || throw(ThermodynamicError("$label contains non-finite entry $v"))
        if v < -tol
            throw(ThermodynamicError("$label contains negative flow $v (below -$tol)"))
        end
        dest[idx] = v < 0.0 ? 0.0 : v
    end
    return dest
end

"""
    flow_network_from_ode(flows, inputs, exports, respirations = nothing; kwargs...) -> FlowNetwork
    flow_network_from_ode(flux_fn, u_eq; kwargs...) -> FlowNetwork

Construct a validated ENA [`FlowNetwork`](@ref) directly from an ODE equilibrium state `u_eq`
and steady-state flux matrix/function `flux_fn`, enforcing thermodynamic conservation and
non-negativity guards.

When `flux_fn` is callable, `flux_fn(u_eq)` may return:
- a `NamedTuple` containing `flows` and optionally `inputs`, `exports`, `respirations`,
  `names`, `living`, `efficiencies`, `gains`, `uptakes`;
- a 4-tuple `(flows, inputs, exports, respirations)` or 3-tuple `(flows, inputs, exports)`;
- a square flow matrix `flows`; or
- an existing [`FlowNetwork`](@ref).

If `respirations` is omitted (`nothing`), respiratory dissipation is closed from steady-state
mass balance `R_i = (IN_i + ∑_k F_{ki}) - (EX_i + ∑_k F_{ik})`, throwing
[`ThermodynamicError`](@ref) whenever outflows exceed inflows (`R_i < -balance_atol`).

# Keyword Arguments
- `names = nothing`: optional compartment names (`Vector{Symbol}`).
- `living = nothing`: optional `Vector{Bool}` indicating living compartments vs. detritus/abiotic pools.
- `efficiencies = nothing`: optional vector of per-compartment conversion efficiencies `e_i` to guard against `e_i > 1`.
- `gains = nothing`, `uptakes = nothing`: optional paired gain and uptake vectors used to verify `gains[i] / uptakes[i] <= 1`.
- `check_balance::Bool = true`: if `true`, throw [`MassBalanceError`](@ref) when `|inflow_i - outflow_i| > balance_atol`.
- `balance_atol::Real = 1e-6`: tolerance for steady-state mass balance and tiny negative rounding noise.
- `efficiency_atol::Real = 1e-12`: tolerance for thermodynamic efficiency bound `e_i <= 1 + efficiency_atol`.
- `strict_thermodynamics::Bool = true`: if `true`, throw [`ThermodynamicError`](@ref) when any conversion efficiency exceeds `1`; if `false`, emit a warning.
"""
function flow_network_from_ode(
        flows::AbstractMatrix{<:Real},
        inputs::AbstractVector{<:Real},
        exports::AbstractVector{<:Real},
        respirations::Union{Nothing, AbstractVector{<:Real}} = nothing;
        names::Union{Nothing, AbstractVector} = nothing,
        living::Union{Nothing, AbstractVector{Bool}} = nothing,
        efficiencies::Union{Nothing, AbstractVector{<:Real}} = nothing,
        gains::Union{Nothing, AbstractVector{<:Real}} = nothing,
        uptakes::Union{Nothing, AbstractVector{<:Real}} = nothing,
        check_balance::Bool = true,
        balance_atol::Real = 1.0e-6,
        efficiency_atol::Real = 1.0e-12,
        strict_thermodynamics::Bool = true,
    )
    n = size(flows, 1)
    (n >= 1 && size(flows, 2) == n) ||
        throw(ArgumentError("flows must be a non-empty square matrix, got size $(size(flows))"))
    (length(inputs) == n && length(exports) == n) ||
        throw(ArgumentError("inputs and exports must have length $n"))
    respirations === nothing || length(respirations) == n ||
        throw(ArgumentError("respirations must have length $n"))

    btol = Float64(balance_atol)
    etol = Float64(efficiency_atol)
    (isfinite(btol) && btol >= 0.0) ||
        throw(ArgumentError("balance_atol must be finite and nonnegative"))
    (isfinite(etol) && etol >= 0.0) ||
        throw(ArgumentError("efficiency_atol must be finite and nonnegative"))

    nms = _normalize_compartment_names(names, n)
    F = Matrix{Float64}(undef, n, n)
    IN = Vector{Float64}(undef, n)
    EX = Vector{Float64}(undef, n)
    _clamp_nonnegative_array!(F, flows, "flows", btol)
    _clamp_nonnegative_array!(IN, inputs, "inputs", btol)
    _clamp_nonnegative_array!(EX, exports, "exports", btol)

    R = Vector{Float64}(undef, n)
    if respirations === nothing
        bad_resp = Symbol[]
        for i in 1:n
            in_i = IN[i] + sum(view(F, :, i))
            out_nonresp = EX[i] + sum(view(F, i, :))
            ri = in_i - out_nonresp
            if ri < -btol
                push!(bad_resp, nms[i])
            end
            R[i] = ri < 0.0 ? 0.0 : ri
        end
        if !isempty(bad_resp)
            throw(
                ThermodynamicError(
                    "outflows exceed inflows (negative implied respiration; conversion efficiency > 1)",
                    groups = bad_resp,
                )
            )
        end
    else
        _clamp_nonnegative_array!(R, respirations, "respirations", btol)
    end

    # Thermodynamic efficiency guard (explicit efficiencies, gains/uptakes, or implied outflow/inflow).
    audit = if efficiencies !== nothing
        check_thermodynamic_efficiency(efficiencies; names = nms, atol = etol)
    elseif gains !== nothing && uptakes !== nothing
        check_thermodynamic_efficiency(gains, uptakes; names = nms, atol = etol)
    else
        implied_out = Float64[EX[i] + sum(view(F, i, :)) for i in 1:n]
        implied_in = Float64[IN[i] + sum(view(F, :, i)) for i in 1:n]
        check_thermodynamic_efficiency(implied_out, implied_in; names = nms, atol = max(etol, btol))
    end

    if !audit.valid
        msg = "thermodynamic efficiency guard violated (e_i must lie in [0, 1]; max e = $(round(audit.max_efficiency; sigdigits = 4)))"
        if strict_thermodynamics
            throw(ThermodynamicError(msg, groups = audit.violations))
        else
            @warn msg violations = audit.violations efficiencies = audit.efficiencies
        end
    end

    net = FlowNetwork(F, IN, EX, R; names = nms, living = living)
    if check_balance
        residuals = flow_balance_residuals(net)
        unbalanced = Symbol[nms[i] for i in 1:n if abs(residuals[i]) > btol]
        if !isempty(unbalanced)
            throw(
                MassBalanceError(
                    "ODE flow network is not mass-balanced (max |residual| = $(maximum(abs, residuals)) > $btol)",
                    groups = unbalanced,
                )
            )
        end
    end
    return net
end

function flow_network_from_ode(
        flux_fn,
        u_eq::AbstractVector{<:Real};
        names::Union{Nothing, AbstractVector} = nothing,
        living::Union{Nothing, AbstractVector{Bool}} = nothing,
        efficiencies::Union{Nothing, AbstractVector{<:Real}} = nothing,
        gains::Union{Nothing, AbstractVector{<:Real}} = nothing,
        uptakes::Union{Nothing, AbstractVector{<:Real}} = nothing,
        check_balance::Bool = true,
        balance_atol::Real = 1.0e-6,
        efficiency_atol::Real = 1.0e-12,
        strict_thermodynamics::Bool = true,
    )
    isempty(u_eq) && throw(ArgumentError("u_eq must be non-empty"))
    btol = Float64(balance_atol)
    (isfinite(btol) && btol >= 0.0) ||
        throw(ArgumentError("balance_atol must be finite and nonnegative"))
    u_clean = Vector{Float64}(undef, length(u_eq))
    for i in eachindex(u_eq)
        ui = Float64(u_eq[i])
        isfinite(ui) || throw(ArgumentError("u_eq[$i] must be finite, got $ui"))
        if ui < -btol
            throw(ThermodynamicError("equilibrium state u_eq[$i] = $ui is negative"))
        end
        u_clean[i] = ui < 0.0 ? 0.0 : ui
    end

    spec = flux_fn(u_clean)
    if spec isa FlowNetwork
        return flow_network_from_ode(
            spec.flows, spec.inputs, spec.exports, spec.respirations;
            names = names === nothing ? spec.names : names,
            living = living === nothing ? spec.living : living,
            efficiencies = efficiencies,
            gains = gains,
            uptakes = uptakes,
            check_balance = check_balance,
            balance_atol = btol,
            efficiency_atol = efficiency_atol,
            strict_thermodynamics = strict_thermodynamics,
        )
    elseif spec isa NamedTuple
        haskey(spec, :flows) ||
            throw(ArgumentError("flux_fn(u_eq) NamedTuple must contain a `:flows` matrix"))
        F = spec.flows
        n = size(F, 1)
        IN = haskey(spec, :inputs) ? spec.inputs : zeros(Float64, n)
        EX = haskey(spec, :exports) ? spec.exports : zeros(Float64, n)
        R = haskey(spec, :respirations) ? spec.respirations : nothing
        nms = names !== nothing ? names : (haskey(spec, :names) ? spec.names : nothing)
        liv = living !== nothing ? living : (haskey(spec, :living) ? spec.living : nothing)
        eff = efficiencies !== nothing ? efficiencies :
            (haskey(spec, :efficiencies) ? spec.efficiencies : nothing)
        g_vec = gains !== nothing ? gains : (haskey(spec, :gains) ? spec.gains : nothing)
        u_vec = uptakes !== nothing ? uptakes : (haskey(spec, :uptakes) ? spec.uptakes : nothing)
        return flow_network_from_ode(
            F, IN, EX, R;
            names = nms, living = liv, efficiencies = eff, gains = g_vec, uptakes = u_vec,
            check_balance = check_balance, balance_atol = btol,
            efficiency_atol = efficiency_atol, strict_thermodynamics = strict_thermodynamics,
        )
    elseif spec isa Tuple
        if length(spec) == 4
            return flow_network_from_ode(
                spec[1], spec[2], spec[3], spec[4];
                names = names, living = living, efficiencies = efficiencies,
                gains = gains, uptakes = uptakes, check_balance = check_balance,
                balance_atol = btol, efficiency_atol = efficiency_atol,
                strict_thermodynamics = strict_thermodynamics,
            )
        elseif length(spec) == 3
            return flow_network_from_ode(
                spec[1], spec[2], spec[3], nothing;
                names = names, living = living, efficiencies = efficiencies,
                gains = gains, uptakes = uptakes, check_balance = check_balance,
                balance_atol = btol, efficiency_atol = efficiency_atol,
                strict_thermodynamics = strict_thermodynamics,
            )
        else
            throw(ArgumentError("flux_fn(u_eq) tuple must have length 3 or 4, got $(length(spec))"))
        end
    elseif spec isa AbstractMatrix{<:Real}
        n = size(spec, 1)
        return flow_network_from_ode(
            spec, zeros(Float64, n), zeros(Float64, n), nothing;
            names = names, living = living, efficiencies = efficiencies,
            gains = gains, uptakes = uptakes, check_balance = check_balance,
            balance_atol = btol, efficiency_atol = efficiency_atol,
            strict_thermodynamics = strict_thermodynamics,
        )
    else
        throw(
            ArgumentError(
                "flux_fn(u_eq) must return a FlowNetwork, NamedTuple, 3/4-Tuple, or Matrix; got $(typeof(spec))"
            )
        )
    end
end

# ------------------------------------------------------------------------------
# Ulanowicz Window of Vitality & Consumer-Channel Entropy Diagnostics
# ------------------------------------------------------------------------------

"""
    WindowOfVitality

Ulanowicz Window of Vitality robustness and consumer-channel redundancy diagnostic returned
by [`window_of_vitality`](@ref) (Ulanowicz et al. 2009).

Combines Ulanowicz's macroscopic robustness curve `R = -a log(a)` (where `a = A / C` is
relative ascendency) with consumer-channel Shannon entropy `H_channels` to detect when high
or seemingly healthy ascendency masks consumer-channel collapse or single-species
extirpation.

# Fields
- `relative_ascendency::Float64`: ascendency-to-capacity ratio `a = A / C ∈ [0, 1]`.
- `robustness::Float64`: Ulanowicz robustness `-a * log(a)` (natural logarithm; peaks at `1/e ≈ 0.3679`).
- `normalized_robustness::Float64`: `e * robustness ∈ [0, 1]`.
- `channel_entropy::Float64`: consumer-channel Shannon entropy `H_channels` in base `log_base`
  across internal consumer trophic inflows.
- `normalized_channel_entropy::Float64`: `H_channels / log_{base}(n_consumers)` when at least
  two consumer compartments exist (`0.0` otherwise).
- `log_base::Float64`: logarithm base used for `channel_entropy` (matches `ENAMetrics.log_base`).
- `consumer_names::Vector{Symbol}`: consumer compartment names included in `H_channels`.
- `consumer_flows::Vector{Float64}`: total internal trophic inflow into each consumer compartment.
- `active_consumers::Int`: number of consumer compartments with positive trophic inflow.
- `extirpated_consumers::Vector{Symbol}`: consumer compartments with zero trophic inflow (`<= flow_atol`).
- `window::Tuple{Float64, Float64}`: empirical Window of Vitality bounds `(lower, upper)` on `a = A / C`.
- `in_window::Bool`: `true` if `lower <= relative_ascendency <= upper`.
- `channel_collapse::Bool`: `true` if consumer channels have collapsed (extirpated consumer,
  zero active consumers, or `H_channels <= entropy_threshold` across `>= 2` consumers).
- `masked_collapse::Bool`: `true` when `channel_collapse` coincides with `relative_ascendency >= lower`
  (ascendency appears healthy or elevated despite consumer-channel collapse).
- `status::Symbol`: summary classification (`:vital`, `:under_organized`, `:hyper_specialized`,
  or `:masked_collapse`).
"""
struct WindowOfVitality
    relative_ascendency::Float64
    robustness::Float64
    normalized_robustness::Float64
    channel_entropy::Float64
    normalized_channel_entropy::Float64
    log_base::Float64
    consumer_names::Vector{Symbol}
    consumer_flows::Vector{Float64}
    active_consumers::Int
    extirpated_consumers::Vector{Symbol}
    window::Tuple{Float64, Float64}
    in_window::Bool
    channel_collapse::Bool
    masked_collapse::Bool
    status::Symbol
end

function _resolve_consumer_indices(
        names::Vector{Symbol},
        consumers::Union{Nothing, AbstractVector},
        trophic_level::Vector{Float64},
        throughflow::Vector{Float64},
        living::Union{Nothing, Vector{Bool}},
        inputs::Union{Nothing, Vector{Float64}},
        flow_atol::Float64,
    )
    n = length(names)
    if consumers !== nothing
        idxs = Int[]
        for c in consumers
            if c isa Integer
                idx = Int(c)
                (1 <= idx <= n) || throw(BoundsError(names, idx))
                push!(idxs, idx)
            elseif c isa Symbol
                idx = findfirst(==(c), names)
                idx === nothing &&
                    throw(ArgumentError("unknown consumer compartment :$c; available: $names"))
                push!(idxs, idx)
            else
                throw(ArgumentError("consumers must be compartment indices or Symbols, got $(typeof(c))"))
            end
        end
        return unique(idxs)
    end

    idxs = Int[]
    for j in 1:n
        is_active_consumer = trophic_level[j] > 1.0 + 1.0e-12
        is_extirpated_consumer = if living !== nothing && inputs !== nothing
            living[j] && inputs[j] <= flow_atol && throughflow[j] <= flow_atol
        else
            throughflow[j] <= flow_atol
        end
        if is_active_consumer || is_extirpated_consumer
            push!(idxs, j)
        end
    end
    return idxs
end

function _compute_window_of_vitality(
        ena::ENAMetrics,
        flows::Matrix{Float64},
        living::Union{Nothing, Vector{Bool}},
        inputs::Union{Nothing, Vector{Float64}};
        consumers::Union{Nothing, AbstractVector} = nothing,
        lower::Real = 0.22,
        upper::Real = 0.65,
        entropy_threshold::Real = 0.1,
        flow_atol::Real = 1.0e-12,
    )
    lo = Float64(lower)
    hi = Float64(upper)
    eth = Float64(entropy_threshold)
    ftol = Float64(flow_atol)
    (0.0 <= lo < hi <= 1.0) ||
        throw(ArgumentError("window bounds must satisfy 0 <= lower < upper <= 1, got ($lower, $upper)"))
    (isfinite(eth) && eth >= 0.0) ||
        throw(ArgumentError("entropy_threshold must be finite and nonnegative"))
    (isfinite(ftol) && ftol >= 0.0) ||
        throw(ArgumentError("flow_atol must be finite and nonnegative"))

    a = clamp(ena.relative_ascendency, 0.0, 1.0)
    rob = (a > 0.0 && a < 1.0) ? -a * log(a) : 0.0
    norm_rob = Float64(MathConstants.e) * rob

    consumer_idxs = _resolve_consumer_indices(
        ena.names, consumers, ena.trophic.trophic_level, ena.throughflow, living, inputs, ftol
    )
    c_names = Symbol[ena.names[idx] for idx in consumer_idxs]
    c_flows = Float64[sum(view(flows, :, idx)) for idx in consumer_idxs]
    active = count(>(ftol), c_flows)
    extirpated = Symbol[c_names[k] for k in eachindex(c_names) if c_flows[k] <= ftol]

    inv_logb = 1.0 / log(ena.log_base)
    tot_q = sum(c_flows)
    h_chan = 0.0
    if tot_q > ftol
        for q in c_flows
            p = q / tot_q
            if p > 1.0e-15
                h_chan -= p * log(p) * inv_logb
            end
        end
    end
    n_cons = length(consumer_idxs)
    norm_h = n_cons >= 2 ? h_chan / (log(Float64(n_cons)) * inv_logb) : 0.0

    in_win = lo <= a <= hi
    chan_collapse = (n_cons > 0 && active == 0) ||
        !isempty(extirpated) ||
        (n_cons >= 2 && h_chan <= eth)
    masked = chan_collapse && (a >= lo)

    status = if masked
        :masked_collapse
    elseif a > hi
        :hyper_specialized
    elseif a < lo
        :under_organized
    else
        :vital
    end

    return WindowOfVitality(
        a, rob, norm_rob, h_chan, norm_h, ena.log_base,
        c_names, c_flows, active, extirpated, (lo, hi),
        in_win, chan_collapse, masked, status,
    )
end

"""
    window_of_vitality(ena::ENAMetrics; consumers = nothing, lower = 0.22, upper = 0.65, entropy_threshold = 0.1, flow_atol = 1e-12) -> WindowOfVitality
    window_of_vitality(net::FlowNetwork; base = 2.0, kwargs...) -> WindowOfVitality
    window_of_vitality(balance::EcopathBalance; base = 2.0, kwargs...) -> WindowOfVitality

Evaluate Ulanowicz's Window of Vitality robustness (`-a * log(a)` where `a = A / C` is
relative ascendency) alongside consumer-channel Shannon entropy `H_channels`.

When called on an [`ENAMetrics`](@ref), internal flows are reconstructed exactly from the
Leontief matrix `N = (I - G)⁻¹` via `F[i, j] = (I - N⁻¹)[i, j] * T_i`. Flags
`masked_collapse = true` (and `status = :masked_collapse`) whenever a seemingly healthy or
hyper-specialized ascendency ratio (`a >= lower`) masks single-species extirpation or
consumer-channel collapse (`H_channels <= entropy_threshold`).
"""
function window_of_vitality(
        ena::ENAMetrics;
        consumers::Union{Nothing, AbstractVector} = nothing,
        lower::Real = 0.22,
        upper::Real = 0.65,
        entropy_threshold::Real = 0.1,
        flow_atol::Real = 1.0e-12,
    )
    n = length(ena.names)
    G = Matrix{Float64}(I, n, n) - inv(ena.leontief_matrix)
    F = Matrix{Float64}(undef, n, n)
    for i in 1:n
        ti = ena.throughflow[i]
        for j in 1:n
            val = G[i, j] * ti
            F[i, j] = val > 0.0 ? val : 0.0
        end
    end
    return _compute_window_of_vitality(
        ena, F, nothing, nothing;
        consumers = consumers, lower = lower, upper = upper,
        entropy_threshold = entropy_threshold, flow_atol = flow_atol,
    )
end

function window_of_vitality(
        net::FlowNetwork;
        base::Real = 2.0,
        consumers::Union{Nothing, AbstractVector} = nothing,
        lower::Real = 0.22,
        upper::Real = 0.65,
        entropy_threshold::Real = 0.1,
        flow_atol::Real = 1.0e-12,
    )
    ena = ena_metrics(net; base = base)
    return _compute_window_of_vitality(
        ena, net.flows, net.living, net.inputs;
        consumers = consumers, lower = lower, upper = upper,
        entropy_threshold = entropy_threshold, flow_atol = flow_atol,
    )
end

function window_of_vitality(
        balance::EcopathBalance;
        base::Real = 2.0,
        consumers::Union{Nothing, AbstractVector} = nothing,
        lower::Real = 0.22,
        upper::Real = 0.65,
        entropy_threshold::Real = 0.1,
        flow_atol::Real = 1.0e-12,
    )
    return window_of_vitality(
        FlowNetwork(balance);
        base = base, consumers = consumers, lower = lower, upper = upper,
        entropy_threshold = entropy_threshold, flow_atol = flow_atol,
    )
end

function Base.show(io::IO, wov::WindowOfVitality)
    print(
        io, "WindowOfVitality(status=:", wov.status,
        ", A/C=", round(wov.relative_ascendency; digits = 4),
        ", robustness=", round(wov.robustness; digits = 4),
        ", H_channels=", round(wov.channel_entropy; digits = 4),
        ", active_consumers=", wov.active_consumers, "/", length(wov.consumer_names),
        ", masked_collapse=", wov.masked_collapse, ")"
    )
    return nothing
end

function Base.show(io::IO, audit::ThermodynamicAudit)
    print(
        io, "ThermodynamicAudit(valid=", audit.valid,
        ", max_efficiency=", round(audit.max_efficiency; digits = 4),
        ", violations=", audit.violations, ")"
    )
    return nothing
end
