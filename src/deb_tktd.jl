# Bioenergetics and ecotoxicology:
#   - StandardDEB: Kooijman (2010) Standard Dynamic Energy Budget (kappa-rule) ODE with
#     state [E, L, E_H, E_R] and exact von Bertalanffy asymptotic scaling L_inf = f * L_m.
#   - GUTSModel: Jager et al. (2011, Environ. Sci. Technol. 45:2529-2540) / EFSA (2018)
#     reduced General Unified Threshold model of Survival (GUTS-RED-SD and GUTS-RED-IT)
#     plus exact LC50(t) calculation.

# ------------------------------------------------------------------------------
# Standard Dynamic Energy Budget (Kooijman 2010)
# ------------------------------------------------------------------------------

"""
    StandardDEB(; p_Am = 22.5, v = 0.02, kappa = 0.8, p_M = 18.0, E_G = 2800.0,
                  k_J = 0.002, E_Hb = 0.275, E_Hp = 50.0, f = 1.0, kappa_R = 0.95,
                  initial_state = nothing)

Immutable Kooijman (2010) Standard Dynamic Energy Budget (DEB) model tracking the four
state variables `u = [E, L, E_H, E_R]`:

- `E`: reserve energy (`J`),
- `L`: structural length (`cm`, structural volume `V = L³`),
- `E_H`: cumulative energy invested in maturation (`J`),
- `E_R`: energy accumulated in the reproduction buffer (`J`).

# Parameters
- `p_Am`: surface-area-specific maximum assimilation rate `{ṗ_Am}` (`J cm⁻² d⁻¹`).
- `v`: energy conductance `v̇` (`cm d⁻¹`).
- `kappa`: kappa-rule allocation fraction to soma `κ ∈ (0, 1)`.
- `p_M`: volume-specific somatic maintenance rate `[ṗ_M]` (`J cm⁻³ d⁻¹`).
- `E_G`: volume-specific cost for structure `[E_G]` (`J cm⁻³`).
- `k_J`: maturity maintenance rate coefficient `k̇_J` (`d⁻¹`).
- `E_Hb`, `E_Hp`: maturity thresholds at birth (`E_H^b`) and puberty (`E_H^p`, `E_Hb < E_Hp`).
- `f`: scaled functional response `f ∈ [0, 1]` (constant food availability).
- `kappa_R`: reproduction conversion efficiency `κ_R ∈ (0, 1]`.
- `initial_state`: optional `[E0, L0, E_H0, E_R0]`; defaults to a newly hatched juvenile at
  birth (`L0 = 0.1 * L_m`, `E0 = f * E_m * L0³`, `E_H0 = E_Hb`, `E_R0 = 0.0`).
"""
struct StandardDEB
    p_Am::Float64
    v::Float64
    kappa::Float64
    p_M::Float64
    E_G::Float64
    k_J::Float64
    E_Hb::Float64
    E_Hp::Float64
    f::Float64
    kappa_R::Float64
    initial_state::Vector{Float64}

    function StandardDEB(;
            p_Am::Real = 22.5, v::Real = 0.02, kappa::Real = 0.8,
            p_M::Real = 18.0, E_G::Real = 2800.0, k_J::Real = 0.002,
            E_Hb::Real = 0.275, E_Hp::Real = 50.0, f::Real = 1.0,
            kappa_R::Real = 0.95,
            initial_state::Union{Nothing, AbstractVector{<:Real}} = nothing
        )
        pos_vals = (p_Am, v, p_M, E_G, E_Hb, E_Hp)
        all(x -> isfinite(x) && x > 0.0, pos_vals) ||
            throw(ArgumentError("p_Am, v, p_M, E_G, E_Hb, and E_Hp must be positive and finite"))
        (isfinite(k_J) && k_J >= 0.0) ||
            throw(ArgumentError("k_J must be finite and nonnegative, got $k_J"))
        (isfinite(kappa) && 0.0 < kappa < 1.0) ||
            throw(ThermodynamicError("kappa allocation fraction must lie strictly in (0, 1), got $kappa"))
        (isfinite(kappa_R) && 0.0 < kappa_R <= 1.0) ||
            throw(ThermodynamicError("kappa_R reproduction efficiency must lie in (0, 1], got $kappa_R"))
        (isfinite(f) && 0.0 <= f <= 1.0) ||
            throw(ArgumentError("scaled functional response f must lie in [0, 1], got $f"))
        Float64(E_Hb) < Float64(E_Hp) ||
            throw(ArgumentError("maturity at birth E_Hb ($E_Hb) must be < maturity at puberty E_Hp ($E_Hp)"))

        pAm_f = Float64(p_Am)
        v_f = Float64(v)
        kap_f = Float64(kappa)
        pM_f = Float64(p_M)
        E_m = pAm_f / v_f
        L_m = kap_f * pAm_f / pM_f

        u0 = if initial_state === nothing
            L0 = 0.1 * L_m
            E0 = max(Float64(f), 0.1) * E_m * L0^3
            Float64[E0, L0, Float64(E_Hb), 0.0]
        else
            vec = Float64.(initial_state)
            (
                length(vec) == 4 && all(isfinite, vec) && vec[1] >= 0.0 && vec[2] > 0.0 &&
                    vec[3] >= 0.0 && vec[4] >= 0.0
            ) ||
                throw(ArgumentError("initial_state must be [E0 >= 0, L0 > 0, E_H0 >= 0, E_R0 >= 0]"))
            vec
        end

        return new(
            pAm_f, v_f, kap_f, pM_f, Float64(E_G), Float64(k_J), Float64(E_Hb),
            Float64(E_Hp), Float64(f), Float64(kappa_R), u0
        )
    end
end

"""
    deb_compound_parameters(model::StandardDEB; f = model.f) -> NamedTuple

Compute Kooijman (2010) compound DEB parameters at scaled functional response `f`:

- `E_m = p_Am / v`: maximum reserve density (`J cm⁻³`),
- `L_m = kappa * p_Am / p_M`: maximum structural length (`cm`),
- `g = E_G / (kappa * E_m)`: energy investment ratio,
- `k_M = p_M / E_G`: somatic maintenance rate coefficient (`d⁻¹`),
- `r_B = k_M / (3 * (1 + f / g))`: von Bertalanffy growth rate (`d⁻¹`),
- `L_inf = f * L_m`: asymptotic structural length (`cm`).
"""
function deb_compound_parameters(model::StandardDEB; f::Real = model.f)
    ff = Float64(f)
    E_m = model.p_Am / model.v
    L_m = model.kappa * model.p_Am / model.p_M
    g = model.E_G / (model.kappa * E_m)
    k_M = model.p_M / model.E_G
    r_B = k_M / (3.0 * (1.0 + ff / g))
    L_inf = ff * L_m
    return (; E_m, L_m, g, k_M, r_B, L_inf)
end

"""
    deb_fluxes(model::StandardDEB, u::AbstractVector, t::Real = 0.0; f = model.f) -> NamedTuple

Compute the instantaneous DEB energy fluxes `(; p_A, p_C, p_S, p_G, p_J, p_R)` at state
`u = [E, L, E_H, E_R]` and scaled functional response `f`. Under positive somatic and
reproductive net fluxes, exact kappa-rule energy conservation holds:
`p_C == (p_S + p_G) + (p_J + p_R)`.
"""
function deb_fluxes(
        model::StandardDEB, u::AbstractVector{T}, t::Real = 0.0;
        f::Real = model.f
    ) where {T <: Real}
    _ = t
    length(u) == 4 || throw(ArgumentError("DEB state must have length 4, got $(length(u))"))
    E, L, E_H, _ = u[1], u[2], u[3], u[4]
    RT = promote_type(T, Float64)
    L_safe = L > RT(1.0e-12) ? L : RT(1.0e-12)
    L2 = L_safe * L_safe
    L3 = L2 * L_safe

    # Assimilation switches on at birth (E_H >= E_Hb).
    p_A = E_H >= model.E_Hb ? RT(f) * model.p_Am * L2 : zero(RT)
    # Exact Kooijman (2010) mobilisation flux p_C = E * (E_G * v * L^2 + p_M * L^3) / (E_G * L^3 + kappa * E).
    p_C = E * (model.E_G * model.v * L2 + model.p_M * L3) /
        (model.E_G * L3 + model.kappa * E)
    p_S = model.p_M * L3
    p_G = max(zero(RT), model.kappa * p_C - p_S)
    E_H_eff = E_H < model.E_Hp ? E_H : RT(model.E_Hp)
    p_J = model.k_J * E_H_eff
    p_R = (1.0 - model.kappa) * p_C - p_J
    return (; p_A, p_C, p_S, p_G, p_J, p_R)
end

"""
    deb_rhs(model::StandardDEB, u::AbstractVector, t::Real = 0.0; f = model.f) -> Vector

Evaluate the Standard DEB time derivative `du/dt = [dE, dL, dE_H, dE_R]`.
"""
function deb_rhs(
        model::StandardDEB, u::AbstractVector{T}, t::Real = 0.0;
        f::Real = model.f
    ) where {T <: Real}
    fl = deb_fluxes(model, u, t; f)
    RT = promote_type(T, Float64)
    L_safe = u[2] > RT(1.0e-12) ? u[2] : RT(1.0e-12)
    dE = fl.p_A - fl.p_C
    dL = fl.p_G / (3.0 * model.E_G * L_safe * L_safe)
    p_R_pos = max(zero(RT), fl.p_R)
    if u[3] < model.E_Hp
        dEH = p_R_pos
        dER = zero(RT)
    else
        dEH = zero(RT)
        dER = p_R_pos
    end
    return [dE, dL, dEH, dER]
end

"""
    DEBSimulation

Result of integrating a [`StandardDEB`](@ref) model with [`simulate_deb`](@ref).

# Fields
- `model::StandardDEB`: simulated DEB model.
- `times::Vector{Float64}`: time grid.
- `E::Vector{Float64}`, `L::Vector{Float64}`, `E_H::Vector{Float64}`, `E_R::Vector{Float64}`:
  reserve, structural length, maturity, and reproduction buffer trajectories.
- `scaled_reserve::Vector{Float64}`: `e(t) = E(t) / (E_m * L(t)³)`.
- `reproduction_rate::Vector{Float64}`: instantaneous reproduction energy flux `κ_R * max(0, p_R)`
  after puberty (`0` before puberty).
- `puberty_time::Union{Nothing,Float64}`: first time `E_H >= E_Hp`, or `nothing` if not reached.
"""
struct DEBSimulation
    model::StandardDEB
    times::Vector{Float64}
    E::Vector{Float64}
    L::Vector{Float64}
    E_H::Vector{Float64}
    E_R::Vector{Float64}
    scaled_reserve::Vector{Float64}
    reproduction_rate::Vector{Float64}
    puberty_time::Union{Nothing, Float64}
end

function _eval_deb_food(food_forcing, default_f::Float64, t::Float64)
    food_forcing === nothing && return default_f
    food_forcing isa Real && return clamp(Float64(food_forcing), 0.0, 1.0)
    return clamp(Float64(food_forcing(t)), 0.0, 1.0)
end

"""
    simulate_deb(model::StandardDEB; tspan = (0.0, 300.0), dt = 0.1,
                 u0 = nothing, food_forcing = nothing) -> DEBSimulation

Integrate `model` over `tspan` via fixed-step 4th-order Runge–Kutta (RK4), optionally with
a time-varying scaled functional response `food_forcing(t) ∈ [0, 1]`.
"""
function simulate_deb(
        model::StandardDEB;
        tspan::Tuple{Real, Real} = (0.0, 300.0),
        dt::Real = 0.1,
        u0::Union{Nothing, AbstractVector{<:Real}} = nothing,
        food_forcing = nothing
    )
    t0, tf = Float64(tspan[1]), Float64(tspan[2])
    tf > t0 || throw(ArgumentError("tspan must satisfy t1 > t0, got $tspan"))
    dt_f = Float64(dt)
    (isfinite(dt_f) && dt_f > 0.0) || throw(ArgumentError("dt must be positive, got $dt"))

    u = u0 === nothing ? copy(model.initial_state) : Float64.(u0)
    (
        length(u) == 4 && all(isfinite, u) && u[1] >= 0.0 && u[2] > 0.0 &&
            u[3] >= 0.0 && u[4] >= 0.0
    ) ||
        throw(ArgumentError("u0 must be [E0 >= 0, L0 > 0, E_H0 >= 0, E_R0 >= 0]"))

    cp = deb_compound_parameters(model)
    E_m = cp.E_m
    n_steps = max(1, ceil(Int, (tf - t0) / dt_f))
    h = (tf - t0) / n_steps

    times = Vector{Float64}(undef, n_steps + 1)
    Ev = Vector{Float64}(undef, n_steps + 1)
    Lv = Vector{Float64}(undef, n_steps + 1)
    EHv = Vector{Float64}(undef, n_steps + 1)
    ERv = Vector{Float64}(undef, n_steps + 1)
    ev = Vector{Float64}(undef, n_steps + 1)
    rrv = Vector{Float64}(undef, n_steps + 1)

    t = t0
    times[1] = t
    Ev[1], Lv[1], EHv[1], ERv[1] = u[1], u[2], u[3], u[4]
    ev[1] = u[1] / (E_m * u[2]^3)
    f0 = _eval_deb_food(food_forcing, model.f, t)
    fl0 = deb_fluxes(model, u, t; f = f0)
    rrv[1] = u[3] >= model.E_Hp ? model.kappa_R * max(0.0, fl0.p_R) : 0.0
    pub_time = u[3] >= model.E_Hp ? t : nothing

    for step in 1:n_steps
        f1 = _eval_deb_food(food_forcing, model.f, t)
        k1 = deb_rhs(model, u, t; f = f1)
        u2 = [
            max(0.0, u[1] + 0.5 * h * k1[1]), max(1.0e-12, u[2] + 0.5 * h * k1[2]),
            min(model.E_Hp, max(0.0, u[3] + 0.5 * h * k1[3])),
            max(0.0, u[4] + 0.5 * h * k1[4]),
        ]
        f2 = _eval_deb_food(food_forcing, model.f, t + 0.5 * h)
        k2 = deb_rhs(model, u2, t + 0.5 * h; f = f2)
        u3 = [
            max(0.0, u[1] + 0.5 * h * k2[1]), max(1.0e-12, u[2] + 0.5 * h * k2[2]),
            min(model.E_Hp, max(0.0, u[3] + 0.5 * h * k2[3])),
            max(0.0, u[4] + 0.5 * h * k2[4]),
        ]
        k3 = deb_rhs(model, u3, t + 0.5 * h; f = f2)
        u4 = [
            max(0.0, u[1] + h * k3[1]), max(1.0e-12, u[2] + h * k3[2]),
            min(model.E_Hp, max(0.0, u[3] + h * k3[3])),
            max(0.0, u[4] + h * k3[4]),
        ]
        f4 = _eval_deb_food(food_forcing, model.f, t + h)
        k4 = deb_rhs(model, u4, t + h; f = f4)
        u = [
            max(0.0, u[1] + (h / 6.0) * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1])),
            max(1.0e-12, u[2] + (h / 6.0) * (k1[2] + 2.0 * k2[2] + 2.0 * k3[2] + k4[2])),
            min(
                model.E_Hp,
                max(0.0, u[3] + (h / 6.0) * (k1[3] + 2.0 * k2[3] + 2.0 * k3[3] + k4[3]))
            ),
            max(0.0, u[4] + (h / 6.0) * (k1[4] + 2.0 * k2[4] + 2.0 * k3[4] + k4[4])),
        ]
        t = t0 + step * h
        times[step + 1] = t
        Ev[step + 1], Lv[step + 1], EHv[step + 1], ERv[step + 1] = u[1], u[2], u[3], u[4]
        ev[step + 1] = u[1] / (E_m * u[2]^3)
        fl = deb_fluxes(model, u, t; f = f4)
        rrv[step + 1] = u[3] >= model.E_Hp ? model.kappa_R * max(0.0, fl.p_R) : 0.0
        if pub_time === nothing && u[3] >= model.E_Hp
            pub_time = t
        end
    end

    return DEBSimulation(model, times, Ev, Lv, EHv, ERv, ev, rrv, pub_time)
end

# ------------------------------------------------------------------------------
# Reduced GUTS Toxicokinetic-Toxicodynamic Model (Jager et al. 2011; EFSA 2018)
# ------------------------------------------------------------------------------

const _VALID_GUTS_VARIANTS = (:sd, :it)

"""
    GUTSModel(; variant = :sd, kd = 0.5, hb = 0.01, bw = 0.4, zw = 1.0,
                mw = 2.0, beta = 3.0, default_concentration = 0.0)

Reduced General Unified Threshold model of Survival (**GUTS-RED**, Jager et al. 2011,
*Environ. Sci. Technol.* 45:2529–2540; EFSA 2018) supporting both canonical variants:

- `variant = :sd` (**GUTS-RED-SD**, Stochastic Death):
  ```math
  \\dot{D}_w = k_d \\bigl(C_w(t) - D_w\\bigr), \\qquad
  \\dot{H} = h_b + b_w \\max(0, D_w - z_w), \\qquad
  S(t) = \\exp(-H(t)).
  ```
- `variant = :it` (**GUTS-RED-IT**, Individual Tolerance, log-logistic threshold CDF):
  ```math
  \\dot{D}_w = k_d \\bigl(C_w(t) - D_w\\bigr), \\qquad
  M_w(t) = \\max_{0 \\le \\tau \\le t} D_w(\\tau), \\qquad
  S(t) = \\frac{\\exp(-h_b t)}{1 + (M_w(t) / m_w)^{\\beta}}.
  ```

# Parameters
- `kd`: dominant toxicokinetic/damage rate constant (`time⁻¹`, `> 0`).
- `hb`: background hazard rate (`time⁻¹`, `>= 0`).
- `bw`: killing rate (`concentration⁻¹ time⁻¹`, `> 0`, used by `:sd`).
- `zw`: no-effect threshold concentration (`>= 0`, used by `:sd`).
- `mw`: median threshold concentration (`> 0`, used by `:it`).
- `beta`: log-logistic threshold shape parameter (`> 0`, used by `:it`).
- `default_concentration`: constant exposure concentration used by `EcologicalInterfaces.simulate`.
"""
struct GUTSModel
    variant::Symbol
    kd::Float64
    hb::Float64
    bw::Float64
    zw::Float64
    mw::Float64
    beta::Float64
    default_concentration::Float64

    function GUTSModel(;
            variant::Symbol = :sd, kd::Real = 0.5, hb::Real = 0.01,
            bw::Real = 0.4, zw::Real = 1.0, mw::Real = 2.0, beta::Real = 3.0,
            default_concentration::Real = 0.0
        )
        variant in _VALID_GUTS_VARIANTS ||
            throw(ArgumentError("GUTS variant must be :sd or :it, got :$variant"))
        (isfinite(kd) && kd > 0.0) ||
            throw(ArgumentError("kd must be positive and finite, got $kd"))
        (isfinite(hb) && hb >= 0.0) ||
            throw(ArgumentError("hb must be nonnegative and finite, got $hb"))
        (isfinite(bw) && bw > 0.0) ||
            throw(ArgumentError("bw must be positive and finite, got $bw"))
        (isfinite(zw) && zw >= 0.0) ||
            throw(ArgumentError("zw must be nonnegative and finite, got $zw"))
        (isfinite(mw) && mw > 0.0) ||
            throw(ArgumentError("mw must be positive and finite, got $mw"))
        (isfinite(beta) && beta > 0.0) ||
            throw(ArgumentError("beta must be positive and finite, got $beta"))
        (isfinite(default_concentration) && default_concentration >= 0.0) ||
            throw(ArgumentError("default_concentration must be nonnegative, got $default_concentration"))
        return new(
            variant, Float64(kd), Float64(hb), Float64(bw), Float64(zw),
            Float64(mw), Float64(beta), Float64(default_concentration)
        )
    end
end

function _eval_concentration(conc, t::Float64)
    c = conc isa Real ? Float64(conc) : Float64(conc(t))
    return max(0.0, c)
end

"""
    guts_rhs(model::GUTSModel, u::AbstractVector, t::Real = 0.0;
             concentration = model.default_concentration) -> Vector

Evaluate the GUTS-RED ODE right-hand side for state `u = [D_w, H]` (scaled internal damage
`D_w` and cumulative hazard `H`). For `:it`, `dH/dt = hb` tracks background hazard while
survival applies the log-logistic individual-tolerance factor to `max_{τ <= t} D_w(τ)`.
"""
function guts_rhs(
        model::GUTSModel, u::AbstractVector{T}, t::Real = 0.0;
        concentration = model.default_concentration
    ) where {T <: Real}
    length(u) == 2 ||
        throw(ArgumentError("GUTS state must have length 2 [D_w, H], got $(length(u))"))
    RT = promote_type(T, Float64)
    cw = RT(_eval_concentration(concentration, Float64(t)))
    dDw = model.kd * (cw - u[1])
    dH = if model.variant === :sd
        RT(model.hb) + model.bw * max(zero(RT), u[1] - model.zw)
    else
        RT(model.hb)
    end
    return [dDw, dH]
end

"""
    guts_survival_analytical(model::GUTSModel, concentration::Real, t::Real) -> Float64

Exact closed-form survival probability `S(t)` under constant external concentration `C >= 0`
for both `:sd` (GUTS-RED-SD) and `:it` (GUTS-RED-IT) starting from `D_w(0) = 0`.
"""
function guts_survival_analytical(model::GUTSModel, concentration::Real, t::Real)
    C = Float64(concentration)
    tf = Float64(t)
    (isfinite(C) && C >= 0.0) || throw(ArgumentError("concentration must be >= 0, got $C"))
    (isfinite(tf) && tf >= 0.0) || throw(ArgumentError("t must be >= 0, got $t"))
    tf == 0.0 && return 1.0

    kd = model.kd
    hb = model.hb
    if model.variant === :sd
        if C <= model.zw
            return exp(-hb * tf)
        end
        tz = -log(1.0 - model.zw / C) / kd
        if tf <= tz
            return exp(-hb * tf)
        end
        h_tox = model.bw * (
            (C - model.zw) * (tf - tz) +
                (C * exp(-kd * tf) - (C - model.zw)) / kd
        )
        return exp(-(hb * tf + max(0.0, h_tox)))
    else
        dw = C * (1.0 - exp(-kd * tf))
        surv_it = dw <= 0.0 ? 1.0 : 1.0 / (1.0 + (dw / model.mw)^model.beta)
        return exp(-hb * tf) * surv_it
    end
end

"""
    GUTSSimulation

Result of simulating a [`GUTSModel`](@ref) with [`simulate_guts`](@ref).

# Fields
- `model::GUTSModel`: simulated GUTS model.
- `times::Vector{Float64}`: time grid.
- `concentration::Vector{Float64}`: external concentration profile `C_w(t)`.
- `damage::Vector{Float64}`: scaled internal damage `D_w(t)`.
- `max_damage::Vector{Float64}`: running maximum damage `M_w(t) = max_{τ <= t} D_w(τ)`.
- `hazard::Vector{Float64}`: cumulative hazard `H(t)` (`-log(S(t))`).
- `survival::Vector{Float64}`: survival probability `S(t) ∈ [0, 1]`.
"""
struct GUTSSimulation
    model::GUTSModel
    times::Vector{Float64}
    concentration::Vector{Float64}
    damage::Vector{Float64}
    max_damage::Vector{Float64}
    hazard::Vector{Float64}
    survival::Vector{Float64}
end

"""
    simulate_guts(model::GUTSModel, concentration = model.default_concentration;
                  tspan = (0.0, 10.0), dt = 0.01) -> GUTSSimulation

Integrate `model` under constant or time-varying exposure `concentration` (`Real` or
callable `C(t)`) over `tspan` via fixed-step 4th-order Runge–Kutta (RK4).
"""
function simulate_guts(
        model::GUTSModel, concentration = model.default_concentration;
        tspan::Tuple{Real, Real} = (0.0, 10.0),
        dt::Real = 0.01
    )
    t0, tf = Float64(tspan[1]), Float64(tspan[2])
    tf > t0 || throw(ArgumentError("tspan must satisfy t1 > t0, got $tspan"))
    dt_f = Float64(dt)
    (isfinite(dt_f) && dt_f > 0.0) || throw(ArgumentError("dt must be positive, got $dt"))
    if concentration isa Real && (!isfinite(concentration) || concentration < 0.0)
        throw(ArgumentError("concentration must be finite and nonnegative, got $concentration"))
    end

    n_steps = max(1, ceil(Int, (tf - t0) / dt_f))
    h = (tf - t0) / n_steps
    times = Vector{Float64}(undef, n_steps + 1)
    cw_v = Vector{Float64}(undef, n_steps + 1)
    dw_v = Vector{Float64}(undef, n_steps + 1)
    mw_v = Vector{Float64}(undef, n_steps + 1)
    hz_v = Vector{Float64}(undef, n_steps + 1)
    sv_v = Vector{Float64}(undef, n_steps + 1)

    u = Float64[0.0, 0.0]
    m_max = 0.0
    t = t0
    times[1] = t
    cw_v[1] = _eval_concentration(concentration, t)
    dw_v[1] = 0.0
    mw_v[1] = 0.0
    hz_v[1] = 0.0
    sv_v[1] = 1.0

    for step in 1:n_steps
        k1 = guts_rhs(model, u, t; concentration)
        k2 = guts_rhs(model, max.(0.0, u .+ (0.5 * h) .* k1), t + 0.5 * h; concentration)
        k3 = guts_rhs(model, max.(0.0, u .+ (0.5 * h) .* k2), t + 0.5 * h; concentration)
        k4 = guts_rhs(model, max.(0.0, u .+ h .* k3), t + h; concentration)
        u = max.(0.0, u .+ (h / 6.0) .* (k1 .+ 2.0 .* k2 .+ 2.0 .* k3 .+ k4))
        t = t0 + step * h
        u[1] > m_max && (m_max = u[1])
        times[step + 1] = t
        cw_v[step + 1] = _eval_concentration(concentration, t)
        dw_v[step + 1] = u[1]
        mw_v[step + 1] = m_max
        if model.variant === :sd
            hz_v[step + 1] = u[2]
            sv_v[step + 1] = exp(-u[2])
        else
            surv_it = m_max <= 0.0 ? 1.0 : 1.0 / (1.0 + (m_max / model.mw)^model.beta)
            s_tot = exp(-u[2]) * surv_it
            sv_v[step + 1] = s_tot
            hz_v[step + 1] = s_tot > 0.0 ? -log(s_tot) : Inf
        end
    end

    return GUTSSimulation(model, times, cw_v, dw_v, mw_v, hz_v, sv_v)
end

function _guts_sd_excess(
        model::GUTSModel, tf::Float64, c_low::Float64,
        target_H::Float64, C::Float64
    )
    C <= c_low && return -target_H
    tz = model.zw == 0.0 ? 0.0 : -log(1.0 - model.zw / C) / model.kd
    htox = model.bw * (
        (C - model.zw) * (tf - tz) +
            (C * exp(-model.kd * tf) - (C - model.zw)) / model.kd
    )
    return htox - target_H
end

"""
    guts_lc50(model::GUTSModel, t::Real; survival_fraction = 0.5) -> Float64

Compute the exact lethal concentration `LC_x(t)` (default `LC50(t)` at
`survival_fraction = 0.5`) reducing background-adjusted survival `S(t) / S_0(t)` to
`survival_fraction` at exposure duration `t > 0`:

- For `:it` (GUTS-RED-IT), exact closed form:
  `LC_x(t) = (m_w / (1 - exp(-k_d t))) * ((1 - p) / p)^(1 / β)`.
- For `:sd` (GUTS-RED-SD), exact monotone root of the analytical toxic hazard equation
  `H_tox(C, t) = -log(p)`.
"""
function guts_lc50(model::GUTSModel, t::Real; survival_fraction::Real = 0.5)
    tf = Float64(t)
    p = Float64(survival_fraction)
    (isfinite(tf) && tf > 0.0) ||
        throw(ArgumentError("exposure duration t must be positive and finite, got $t"))
    (isfinite(p) && 0.0 < p < 1.0) ||
        throw(ArgumentError("survival_fraction must lie strictly in (0, 1), got $survival_fraction"))

    frac_build = 1.0 - exp(-model.kd * tf)
    if model.variant === :it
        odds = (1.0 - p) / p
        return (model.mw / frac_build) * odds^(1.0 / model.beta)
    end

    target_H = -log(p)
    c_low = model.zw / frac_build
    c_high = max(c_low + 1.0, 2.0 * (c_low + target_H / (model.bw * tf)))
    while _guts_sd_excess(model, tf, c_low, target_H, c_high) < 0.0
        c_high *= 2.0
    end
    return _bisect_root(
        C -> _guts_sd_excess(model, tf, c_low, target_H, C), c_low,
        c_high; tol = 1.0e-13, maxiter = 140
    )
end
