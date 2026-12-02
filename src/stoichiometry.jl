# Closed biogeochemical NPZD nutrient cycling and ecological stoichiometry:
#   - NPZDModel: Nutrient-Phytoplankton-Zooplankton-Detritus ODE (Fasham et al. 1990;
#     Edwards 2001; Franks 2002) with exact closed-system stoichiometric mass conservation.
#   - LoladzeModel: Loladze, Kuang & Elser (2000, Bull. Math. Biol. 62:1137-1162)
#     stoichiometric producer-grazer model exhibiting the light-enrichment Hopf bifurcation
#     and stoichiometric grazer extinction (paradox of energy enrichment).

# ------------------------------------------------------------------------------
# Biogeochemical NPZD Model
# ------------------------------------------------------------------------------

"""
    NPZDModel(; v_max = 1.5, k_n = 0.5, g_max = 1.0, k_p = 0.5,
                assimilation = 0.7, m_p = 0.1, e_z = 0.15, m_z = 0.1,
                m_z_quad = 0.0, remin = 0.2, external_input = 0.0,
                sinking_loss = 0.0, initial_state = [2.0, 0.5, 0.3, 0.2])

Four-compartment Nutrient–Phytoplankton–Zooplankton–Detritus (`u = [N, P, Z, D]`)
biogeochemical ODE model:

```math
\\begin{aligned}
\\dot{N} &= I - v_{\\max} \\frac{N}{k_n + N} P + e_z Z + r_D D, \\\\
\\dot{P} &= v_{\\max} \\frac{N}{k_n + N} P - g_{\\max} \\frac{P}{k_p + P} Z - m_p P, \\\\
\\dot{Z} &= \\beta g_{\\max} \\frac{P}{k_p + P} Z - e_z Z - m_z Z - m_{z2} Z^2, \\\\
\\dot{D} &= (1 - \\beta) g_{\\max} \\frac{P}{k_p + P} Z + m_p P + m_z Z + m_{z2} Z^2 - (r_D + L_D) D.
\\end{aligned}
```

When `external_input == 0` and `sinking_loss == 0`, the system is closed and satisfies exact
mass conservation `N(t) + P(t) + Z(t) + D(t) == M_total` (stoichiometric cokernel invariant
`1ᵀ S == 0`).
"""
struct NPZDModel
    v_max::Float64
    k_n::Float64
    g_max::Float64
    k_p::Float64
    assimilation::Float64
    m_p::Float64
    e_z::Float64
    m_z::Float64
    m_z_quad::Float64
    remin::Float64
    external_input::Float64
    sinking_loss::Float64
    initial_state::Vector{Float64}

    function NPZDModel(;
            v_max::Real = 1.5, k_n::Real = 0.5, g_max::Real = 1.0, k_p::Real = 0.5,
            assimilation::Real = 0.7, m_p::Real = 0.1, e_z::Real = 0.15,
            m_z::Real = 0.1, m_z_quad::Real = 0.0, remin::Real = 0.2,
            external_input::Real = 0.0, sinking_loss::Real = 0.0,
            initial_state::AbstractVector{<:Real} = [2.0, 0.5, 0.3, 0.2]
        )
        vals = (
            v_max, k_n, g_max, k_p, assimilation, m_p, e_z, m_z, m_z_quad, remin,
            external_input, sinking_loss,
        )
        all(isfinite, vals) ||
            throw(ArgumentError("all NPZDModel parameters must be finite"))
        (v_max > 0 && k_n > 0 && g_max >= 0 && k_p > 0) ||
            throw(ArgumentError("v_max, k_n, k_p must be positive and g_max nonnegative"))
        (0.0 < assimilation <= 1.0) ||
            throw(
            StoichiometryError(
                "assimilation efficiency must lie in (0, 1], got $assimilation";
                parameter = :assimilation
            )
        )
        (
            m_p >= 0 && e_z >= 0 && m_z >= 0 && m_z_quad >= 0 && remin >= 0 &&
                external_input >= 0 && sinking_loss >= 0
        ) ||
            throw(ArgumentError("mortality, excretion, remineralisation, input, and sinking rates must be nonnegative"))
        u0 = Float64.(initial_state)
        (length(u0) == 4 && all(x -> isfinite(x) && x >= 0.0, u0)) ||
            throw(ArgumentError("initial_state must be a length-4 nonnegative finite vector [N, P, Z, D]"))
        return new(
            Float64(v_max), Float64(k_n), Float64(g_max), Float64(k_p),
            Float64(assimilation), Float64(m_p), Float64(e_z), Float64(m_z),
            Float64(m_z_quad), Float64(remin), Float64(external_input),
            Float64(sinking_loss), u0
        )
    end
end

"""
    npzd_stoichiometry_matrix(model::NPZDModel) -> Matrix{Float64}

Return the `4 × 6` internal reaction stoichiometry matrix `S` of `model` for the six
internal fluxes `[uptake, grazing, phyto_mortality, zoo_excretion, zoo_mortality,
remineralisation]`. Every column sums to zero (`ones(4)' * S == zeros(1, 6)`), expressing
exact conservation of nutrient mass inside the closed biogeochemical network.
"""
function npzd_stoichiometry_matrix(model::NPZDModel)
    beta = model.assimilation
    # Rows: N, P, Z, D
    # Cols: uptake, grazing, P->D mortality, Z->N excretion, Z->D mortality, D->N remin
    return Float64[
        -1.0 0.0 0.0 1.0 0.0 1.0;
        1.0 -1.0 -1.0 0.0 0.0 0.0;
        0.0 beta 0.0 -1.0 -1.0 0.0;
        0.0 1.0 - beta 1.0 0.0 1.0 -1.0
    ]
end

"""
    npzd_rhs(model::NPZDModel, u::AbstractVector, t::Real = 0.0) -> Vector

Evaluate the NPZD time derivative `du/dt = [dN, dP, dZ, dD]` at state `u = [N, P, Z, D]`.
Generic in `eltype(u)` for exact `ForwardDiff` differentiation.
"""
function npzd_rhs(model::NPZDModel, u::AbstractVector{T}, t::Real = 0.0) where {T <: Real}
    _ = t
    length(u) == 4 ||
        throw(ArgumentError("NPZD state must have length 4, got $(length(u))"))
    N, P, Z, D = u[1], u[2], u[3], u[4]
    uptake = model.v_max * (N / (model.k_n + N)) * P
    grazing = model.g_max * (P / (model.k_p + P)) * Z
    z_mort = model.m_z * Z + model.m_z_quad * Z * Z
    dN = model.external_input - uptake + model.e_z * Z + model.remin * D
    dP = uptake - grazing - model.m_p * P
    dZ = model.assimilation * grazing - model.e_z * Z - z_mort
    dD = (1.0 - model.assimilation) * grazing + model.m_p * P + z_mort -
        (model.remin + model.sinking_loss) * D
    return [dN, dP, dZ, dD]
end

"""
    NPZDSimulation

Result of integrating an [`NPZDModel`](@ref) with [`simulate_npzd`](@ref).

# Fields
- `model::NPZDModel`: simulated model.
- `times::Vector{Float64}`: time grid.
- `N::Vector{Float64}`, `P::Vector{Float64}`, `Z::Vector{Float64}`, `D::Vector{Float64}`:
  compartment trajectories.
- `total_mass::Vector{Float64}`: `N .+ P .+ Z .+ D` at every time point.
- `max_mass_drift::Float64`: maximum `|total_mass(t) - total_mass(0)|` over `tspan`.
"""
struct NPZDSimulation
    model::NPZDModel
    times::Vector{Float64}
    N::Vector{Float64}
    P::Vector{Float64}
    Z::Vector{Float64}
    D::Vector{Float64}
    total_mass::Vector{Float64}
    max_mass_drift::Float64
end

"""
    simulate_npzd(model::NPZDModel; tspan = (0.0, 200.0), dt = 0.05,
                  u0 = nothing) -> NPZDSimulation

Integrate `model` over `tspan` using fixed-step 4th-order Runge–Kutta (RK4). For closed
systems (`external_input == 0`, `sinking_loss == 0`), RK4 preserves the linear mass
invariant `N(t) + P(t) + Z(t) + D(t) == M_total` to machine precision.
"""
function simulate_npzd(
        model::NPZDModel;
        tspan::Tuple{Real, Real} = (0.0, 200.0),
        dt::Real = 0.05,
        u0::Union{Nothing, AbstractVector{<:Real}} = nothing
    )
    t0, tf = Float64(tspan[1]), Float64(tspan[2])
    tf > t0 || throw(ArgumentError("tspan must satisfy t1 > t0, got $tspan"))
    dt_f = Float64(dt)
    (isfinite(dt_f) && dt_f > 0.0) || throw(ArgumentError("dt must be positive, got $dt"))

    u = u0 === nothing ? copy(model.initial_state) : Float64.(u0)
    (length(u) == 4 && all(x -> isfinite(x) && x >= 0.0, u)) ||
        throw(ArgumentError("u0 must be a length-4 nonnegative finite vector"))

    n_steps = max(1, ceil(Int, (tf - t0) / dt_f))
    h = (tf - t0) / n_steps
    times = Vector{Float64}(undef, n_steps + 1)
    Nv = Vector{Float64}(undef, n_steps + 1)
    Pv = Vector{Float64}(undef, n_steps + 1)
    Zv = Vector{Float64}(undef, n_steps + 1)
    Dv = Vector{Float64}(undef, n_steps + 1)
    M_tot = Vector{Float64}(undef, n_steps + 1)

    times[1] = t0
    Nv[1], Pv[1], Zv[1], Dv[1] = u[1], u[2], u[3], u[4]
    M_tot[1] = sum(u)
    m0 = M_tot[1]
    max_drift = 0.0

    t = t0
    for step in 1:n_steps
        k1 = npzd_rhs(model, u, t)
        k2 = npzd_rhs(model, u .+ (0.5 * h) .* k1, t + 0.5 * h)
        k3 = npzd_rhs(model, u .+ (0.5 * h) .* k2, t + 0.5 * h)
        k4 = npzd_rhs(model, u .+ h .* k3, t + h)
        u = u .+ (h / 6.0) .* (k1 .+ 2.0 .* k2 .+ 2.0 .* k3 .+ k4)
        t = t0 + step * h
        times[step + 1] = t
        Nv[step + 1], Pv[step + 1], Zv[step + 1], Dv[step + 1] = u[1], u[2], u[3], u[4]
        ms = sum(u)
        M_tot[step + 1] = ms
        drift = abs(ms - m0)
        drift > max_drift && (max_drift = drift)
    end

    return NPZDSimulation(model, times, Nv, Pv, Zv, Dv, M_tot, max_drift)
end

# ------------------------------------------------------------------------------
# Loladze, Kuang & Elser (2000) Stoichiometric Producer-Grazer Model
# ------------------------------------------------------------------------------

"""
    LoladzeModel(; b = 1.2, K = 0.5, P_total = 0.025, q = 0.0038, theta = 0.03,
                   c = 0.8, a = 0.25, e_hat = 0.8, d = 0.25,
                   initial_state = [0.2, 0.1])

Stoichiometric producer–grazer ODE model of **Loladze, Kuang & Elser (2000, *Bulletin of
Mathematical Biology* 62:1137–1162)** with state `u = [x, y]` (producer carbon biomass `x`
and grazer carbon biomass `y`, both in `mg C L⁻¹`):

```math
\\begin{aligned}
\\dot{x} &= b x \\left(1 - \\frac{x}{\\min\\bigl(K, (P_{\\mathrm{tot}} - \\theta y)/q\\bigr)}\\right) - \\frac{c x}{a + x} y, \\\\
\\dot{y} &= \\hat{e} \\min\\!\\left(1, \\frac{P_{\\mathrm{tot}} - \\theta y}{\\theta x}\\right) \\frac{c x}{a + x} y - d y.
\\end{aligned}
```

Defaults match Table 1 of Loladze, Kuang & Elser (2000) for the pelagic algae–*Daphnia*
system; sweeping light carrying capacity `K ∈ [0.25, 2.0]` traverses the carbon-limited
equilibrium, the supercritical Hopf limit cycle, stoichiometric restabilisation, and
deterministic grazer extinction at high light (the paradox of energy enrichment).
"""
struct LoladzeModel
    b::Float64
    K::Float64
    P_total::Float64
    q::Float64
    theta::Float64
    c::Float64
    a::Float64
    e_hat::Float64
    d::Float64
    initial_state::Vector{Float64}

    function LoladzeModel(;
            b::Real = 1.2, K::Real = 0.5, P_total::Real = 0.025,
            q::Real = 0.0038, theta::Real = 0.03, c::Real = 0.8,
            a::Real = 0.25, e_hat::Real = 0.8, d::Real = 0.25,
            initial_state::AbstractVector{<:Real} = [0.2, 0.1]
        )
        vals = (b, K, P_total, q, theta, c, a, e_hat, d)
        all(x -> isfinite(x) && x > 0.0, vals) ||
            throw(ArgumentError("all LoladzeModel kinetic parameters must be positive and finite"))
        Float64(q) < Float64(theta) ||
            throw(
            StoichiometryError(
                "minimal producer P:C quota q ($q) must be strictly less than grazer quota theta ($theta)";
                parameter = :q
            )
        )
        Float64(e_hat) <= 1.0 ||
            throw(
            StoichiometryError(
                "maximal production efficiency e_hat must lie in (0, 1], got $e_hat";
                parameter = :e_hat
            )
        )
        u0 = Float64.(initial_state)
        (length(u0) == 2 && all(x -> isfinite(x) && x >= 0.0, u0)) ||
            throw(ArgumentError("initial_state must be a length-2 nonnegative vector [x0, y0]"))
        Float64(theta) * u0[2] < Float64(P_total) ||
            throw(
            StoichiometryError(
                "initial grazer phosphorus theta * y0 = $(theta * u0[2]) must be strictly less than P_total = $P_total";
                parameter = :P_total
            )
        )
        return new(
            Float64(b), Float64(K), Float64(P_total), Float64(q), Float64(theta),
            Float64(c), Float64(a), Float64(e_hat), Float64(d), u0
        )
    end
end

"""
    loladze_quota(model::LoladzeModel, x::Real, y::Real) -> Float64

Producer phosphorus-to-carbon quota `Q(x, y) = (P_total - theta * y) / x` (returning `Inf`
when `x == 0` and `P_total > theta * y`).
"""
function loladze_quota(model::LoladzeModel, x::Real, y::Real)
    p_avail = max(0.0, model.P_total - model.theta * Float64(y))
    xf = Float64(x)
    return xf > 0.0 ? p_avail / xf : Inf
end

"""
    loladze_rhs(model::LoladzeModel, u::AbstractVector, t::Real = 0.0) -> Vector

Evaluate the Loladze–Kuang–Elser (2000) stoichiometric ODE right-hand side at `u = [x, y]`.
Generic in `eltype(u)` so `ForwardDiff.jacobian` and `ResilienceCore.linearise` work
directly at any smooth (non-kink) state.
"""
function loladze_rhs(model::LoladzeModel, u::AbstractVector{T}, t::Real = 0.0) where {T <: Real}
    _ = t
    length(u) == 2 ||
        throw(ArgumentError("Loladze state must have length 2, got $(length(u))"))
    x, y = u[1], u[2]
    RT = promote_type(T, Float64)
    eps_x = RT(1.0e-12)
    x_safe = x > eps_x ? x : eps_x
    p_avail = model.P_total - model.theta * y
    p_safe = p_avail > eps_x ? p_avail : eps_x
    k_p = p_safe / model.q
    k_eff = model.K < k_p ? RT(model.K) : k_p
    fx = (model.c * x_safe) / (model.a + x_safe)
    ratio = p_safe / (model.theta * x_safe)
    liebig = ratio < one(RT) ? ratio : one(RT)
    dx = model.b * x * (one(RT) - x / k_eff) - fx * y
    dy = model.e_hat * liebig * fx * y - model.d * y
    return [dx, dy]
end

function _loladze_p_limited_residual(m::LoladzeModel, x::Float64)
    y = m.P_total / m.theta - m.d * (m.a + x) / (m.e_hat * m.c)
    p_avail = m.P_total - m.theta * y
    k_eff = min(m.K, p_avail / m.q)
    return m.b * (1.0 - x / k_eff) - (m.c / (m.a + x)) * y
end

function _bisect_root(f, lo::Float64, hi::Float64; tol::Float64 = 1.0e-13, maxiter::Int = 120)
    flo = f(lo)
    fhi = f(hi)
    abs(flo) <= tol && return lo
    abs(fhi) <= tol && return hi
    for _ in 1:maxiter
        mid = 0.5 * (lo + hi)
        fmid = f(mid)
        if abs(fmid) <= tol || (hi - lo) <= tol * max(1.0, abs(mid))
            return mid
        end
        if (flo > 0.0) == (fmid > 0.0)
            lo = mid
            flo = fmid
        else
            hi = mid
            fhi = fmid
        end
    end
    return 0.5 * (lo + hi)
end

function _has_equilibrium_state(eqs, u::Vector{Float64}, tol::Float64)
    for e in eqs
        norm(e.state - u) < tol && return true
    end
    return false
end

function _loladze_stability(model::LoladzeModel, u::Vector{Float64})
    J = ForwardDiff.jacobian(z -> loladze_rhs(model, z), u)
    eigs = eigvals(Matrix{Float64}(J))
    sa = maximum(real, eigs)
    return sa, sa < -1.0e-9
end

"""
    loladze_equilibria(model::LoladzeModel) -> Vector{NamedTuple}

Enumerate all ecologically feasible non-trivial equilibria of `model` (carbon-limited
interior, phosphorus-limited interior, and grazer-extinct boundary equilibrium
`[min(K, P_total / q), 0]`), annotating each with its `state`, `regime`, `quota`,
`spectral_abscissa`, and local asymptotic stability `stable::Bool`.

Captures the bistability and saddle-node/homoclinic transitions of Loladze, Kuang & Elser
(2000, *Bull. Math. Biol.* 62:1137–1162).
"""
function loladze_equilibria(model::LoladzeModel)
    k_max = min(model.K, model.P_total / model.q)
    out = NamedTuple{
        (:state, :regime, :quota, :spectral_abscissa, :stable),
        Tuple{Vector{Float64}, Symbol, Float64, Float64, Bool},
    }[]

    # Branch 1: Carbon-limited interior equilibrium (Q >= theta, e_hat * f(x*) = d).
    if model.e_hat * model.c > model.d
        x_c = (model.a * model.d) / (model.e_hat * model.c - model.d)
        if x_c > 0.0 && x_c < k_max
            fx = model.c * x_c / (model.a + x_c)
            y_1a = model.b * x_c * (1.0 - x_c / model.K) / fx
            if y_1a > 0.0
                p_avail = model.P_total - model.theta * y_1a
                if p_avail >= model.theta * x_c - 1.0e-12 &&
                        p_avail >= model.q * model.K - 1.0e-12
                    u = [x_c, y_1a]
                    sa, st = _loladze_stability(model, u)
                    push!(
                        out,
                        (;
                            state = u, regime = :carbon_limited, quota = p_avail / x_c,
                            spectral_abscissa = sa, stable = st,
                        )
                    )
                end
            end
            # Subcase 1b: P-limited producer carrying capacity
            A = model.theta * fx
            B = -(model.P_total * fx + model.b * x_c * model.theta)
            C = model.b * x_c * (model.P_total - model.q * x_c)
            disc = B^2 - 4.0 * A * C
            if disc >= 0.0
                sdisc = sqrt(disc)
                for y_cand in ((-B - sdisc) / (2.0 * A), (-B + sdisc) / (2.0 * A))
                    y_cand > 0.0 || continue
                    p_avail = model.P_total - model.theta * y_cand
                    if p_avail > 0.0 && p_avail >= model.theta * x_c - 1.0e-12 &&
                            p_avail <= model.q * model.K + 1.0e-12
                        u_cand = [x_c, y_cand]
                        if !_has_equilibrium_state(out, u_cand, 1.0e-8)
                            sa, st = _loladze_stability(model, u_cand)
                            push!(
                                out,
                                (;
                                    state = u_cand, regime = :carbon_limited,
                                    quota = p_avail / x_c, spectral_abscissa = sa, stable = st,
                                )
                            )
                        end
                    end
                end
            end
        end
    end

    # Branch 2: Phosphorus-limited interior equilibria (Q < theta).
    x_min = model.e_hat * model.c > model.d ?
        (model.a * model.d) / (model.e_hat * model.c - model.d) : 0.0
    x_yzero = (model.P_total * model.e_hat * model.c) / (model.theta * model.d) - model.a
    x_upper = min(k_max, x_yzero)
    if x_upper > x_min + 1.0e-12
        n_scan = 400
        xs = range(x_min + 1.0e-10, x_upper - 1.0e-10; length = n_scan)
        r_prev = _loladze_p_limited_residual(model, xs[1])
        for k in 2:n_scan
            r_cur = _loladze_p_limited_residual(model, xs[k])
            if r_prev * r_cur <= 0.0
                xr = _bisect_root(
                    x -> _loladze_p_limited_residual(model, x), xs[k - 1],
                    xs[k]
                )
                yr = model.P_total / model.theta -
                    model.d * (model.a + xr) / (model.e_hat * model.c)
                if yr > 0.0 &&
                        (model.P_total - model.theta * yr) <= model.theta * xr + 1.0e-10
                    u_pl = [xr, yr]
                    if !_has_equilibrium_state(out, u_pl, 1.0e-7)
                        sa, st = _loladze_stability(model, u_pl)
                        push!(
                            out,
                            (;
                                state = u_pl, regime = :phosphorus_limited,
                                quota = (model.P_total - model.theta * yr) / xr,
                                spectral_abscissa = sa, stable = st,
                            )
                        )
                    end
                end
            end
            r_prev = r_cur
        end
    end

    # Branch 3: Producer-only boundary equilibrium [k_max, 0].
    u_bnd = [k_max, 0.0]
    q_bnd = model.P_total / k_max
    # Exact boundary invasion eigenvalue for grazer: e_hat * min(1, q_bnd/theta) * f(k_max) - d
    fx_bnd = model.c * k_max / (model.a + k_max)
    inv_eig = model.e_hat * min(1.0, q_bnd / model.theta) * fx_bnd - model.d
    sa_bnd = max(-model.b, inv_eig)
    push!(
        out,
        (;
            state = u_bnd, regime = :grazer_extinct, quota = q_bnd,
            spectral_abscissa = sa_bnd, stable = (sa_bnd < -1.0e-9),
        )
    )

    return out
end

"""
    loladze_equilibrium(model::LoladzeModel) -> NamedTuple

Return the canonical equilibrium `(; state, regime, quota, spectral_abscissa, stable)` of
`model` selected from [`loladze_equilibria`](@ref):

1. If a locally stable interior coexistence equilibrium exists, return it (preferring the
   highest grazer biomass if multiple stable coexistence states exist).
2. Else if the grazer-extinct boundary equilibrium `[min(K, P_total / q), 0]` is locally
   stable (paradox of energy enrichment), return it.
3. Else (Hopf limit-cycle regime where all equilibria are unstable), return the interior
   coexistence equilibrium around which the limit cycle oscillates.
"""
function loladze_equilibrium(model::LoladzeModel)
    eqs = loladze_equilibria(model)
    stable_int = filter(e -> e.regime !== :grazer_extinct && e.stable, eqs)
    if !isempty(stable_int)
        return stable_int[argmax([e.state[2] for e in stable_int])]
    end
    bnd = eqs[end]
    bnd.stable && return bnd
    int_eqs = filter(e -> e.regime !== :grazer_extinct, eqs)
    !isempty(int_eqs) && return first(int_eqs)
    return bnd
end

"""
    LoladzeSimulation

Result of integrating a [`LoladzeModel`](@ref) with [`simulate_loladze`](@ref).

# Fields
- `model::LoladzeModel`: simulated model.
- `times::Vector{Float64}`: time grid.
- `producer::Vector{Float64}`: algal carbon biomass trajectory `x(t)`.
- `grazer::Vector{Float64}`: *Daphnia* carbon biomass trajectory `y(t)`.
- `quota::Vector{Float64}`: producer P:C ratio `Q(t) = (P_total - theta * y(t)) / x(t)`.
- `grazer_persisted::Bool`: `true` if `grazer[end] > extinction_threshold`.
"""
struct LoladzeSimulation
    model::LoladzeModel
    times::Vector{Float64}
    producer::Vector{Float64}
    grazer::Vector{Float64}
    quota::Vector{Float64}
    grazer_persisted::Bool
end

"""
    simulate_loladze(model::LoladzeModel; tspan = (0.0, 400.0), dt = 0.05,
                     u0 = nothing, extinction_threshold = 1e-4) -> LoladzeSimulation

Integrate the Loladze–Kuang–Elser (2000) stoichiometric ODE over `tspan` via fixed-step
4th-order Runge–Kutta (RK4).
"""
function simulate_loladze(
        model::LoladzeModel;
        tspan::Tuple{Real, Real} = (0.0, 400.0),
        dt::Real = 0.05,
        u0::Union{Nothing, AbstractVector{<:Real}} = nothing,
        extinction_threshold::Real = 1.0e-4
    )
    t0, tf = Float64(tspan[1]), Float64(tspan[2])
    tf > t0 || throw(ArgumentError("tspan must satisfy t1 > t0, got $tspan"))
    dt_f = Float64(dt)
    (isfinite(dt_f) && dt_f > 0.0) || throw(ArgumentError("dt must be positive, got $dt"))

    u = u0 === nothing ? copy(model.initial_state) : Float64.(u0)
    (length(u) == 2 && all(x -> isfinite(x) && x >= 0.0, u)) ||
        throw(ArgumentError("u0 must be a length-2 nonnegative finite vector"))
    model.theta * u[2] < model.P_total ||
        throw(
        StoichiometryError(
            "initial grazer phosphorus exceeds P_total";
            parameter = :P_total
        )
    )

    n_steps = max(1, ceil(Int, (tf - t0) / dt_f))
    h = (tf - t0) / n_steps
    times = Vector{Float64}(undef, n_steps + 1)
    xv = Vector{Float64}(undef, n_steps + 1)
    yv = Vector{Float64}(undef, n_steps + 1)
    qv = Vector{Float64}(undef, n_steps + 1)

    times[1] = t0
    xv[1], yv[1] = u[1], u[2]
    qv[1] = loladze_quota(model, u[1], u[2])

    y_cap = (model.P_total - 1.0e-12) / model.theta
    t = t0
    for step in 1:n_steps
        k1 = loladze_rhs(model, u, t)
        u2 = [max(0.0, u[1] + 0.5 * h * k1[1]), clamp(u[2] + 0.5 * h * k1[2], 0.0, y_cap)]
        k2 = loladze_rhs(model, u2, t + 0.5 * h)
        u3 = [max(0.0, u[1] + 0.5 * h * k2[1]), clamp(u[2] + 0.5 * h * k2[2], 0.0, y_cap)]
        k3 = loladze_rhs(model, u3, t + 0.5 * h)
        u4 = [max(0.0, u[1] + h * k3[1]), clamp(u[2] + h * k3[2], 0.0, y_cap)]
        k4 = loladze_rhs(model, u4, t + h)
        u = [
            max(0.0, u[1] + (h / 6.0) * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1])),
            clamp(
                u[2] + (h / 6.0) * (k1[2] + 2.0 * k2[2] + 2.0 * k3[2] + k4[2]), 0.0,
                y_cap
            ),
        ]
        t = t0 + step * h
        times[step + 1] = t
        xv[step + 1], yv[step + 1] = u[1], u[2]
        qv[step + 1] = loladze_quota(model, u[1], u[2])
    end

    return LoladzeSimulation(
        model, times, xv, yv, qv,
        yv[end] > Float64(extinction_threshold)
    )
end
