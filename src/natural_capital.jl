# Natural capital accounting and declining social discount rates
# (Weitzman 1998, J. Environ. Econ. Manag. 36:201-208; Arrow et al. 2013;
# Loewenstein & Prelec 1992; Ramsey 1928).

# ------------------------------------------------------------------------------
# Discount Factors & Schedules
# ------------------------------------------------------------------------------

"""
    constant_discount(r::Real, t::Real; discrete = false) -> Float64

Constant exponential discount factor `exp(-r * t)` (continuous, default) or
`(1 + r)^(-t)` (when `discrete = true`) at horizon `t >= 0`.
"""
function constant_discount(r::Real, t::Real; discrete::Bool=false)
    rf, tf = Float64(r), Float64(t)
    (isfinite(rf) && isfinite(tf) && tf >= 0.0) ||
        throw(ArgumentError("r must be finite and t >= 0, got r=$r, t=$t"))
    if discrete
        rf > -1.0 || throw(ArgumentError("discrete discount rate must exceed -1, got $r"))
        return (1.0 + rf)^(-tf)
    end
    return exp(-rf * tf)
end

"""
    hyperbolic_discount(r::Real, k::Real, t::Real) -> Float64

Generalised hyperbolic discount factor (Loewenstein & Prelec 1992)
`(1 + k * t)^(-r / k)` for rate `r >= 0`, curvature `k >= 0`, and horizon `t >= 0`.
Recovers [`constant_discount`](@ref)`(r, t)` continuously in the limit `k -> 0+`.
"""
function hyperbolic_discount(r::Real, k::Real, t::Real)
    rf, kf, tf = Float64(r), Float64(k), Float64(t)
    (isfinite(rf) && rf >= 0.0) ||
        throw(ArgumentError("r must be finite and nonnegative, got $r"))
    (isfinite(kf) && kf >= 0.0) ||
        throw(ArgumentError("k must be finite and nonnegative, got $k"))
    (isfinite(tf) && tf >= 0.0) ||
        throw(ArgumentError("t must be finite and nonnegative, got $t"))
    kf == 0.0 && return exp(-rf * tf)
    return (1.0 + kf * tf)^(-rf / kf)
end

"""
    ramsey_rate(delta::Real, eta::Real, g::Real) -> Float64

Ramsey (1928) social discount rate `r = delta + eta * g`, combining pure rate of time
preference `delta`, elasticity of marginal utility of consumption `eta`, and per-capita
consumption growth rate `g`.
"""
function ramsey_rate(delta::Real, eta::Real, g::Real)
    df, ef, gf = Float64(delta), Float64(eta), Float64(g)
    (isfinite(df) && isfinite(ef) && isfinite(gf)) ||
        throw(ArgumentError("Ramsey parameters delta, eta, g must be finite"))
    return df + ef * gf
end

"""
    ramsey_discount(delta::Real, eta::Real, g::Real, t::Real) -> Float64

Exponential discount factor `exp(-(delta + eta * g) * t)` under the Ramsey (1928) rule.
"""
function ramsey_discount(delta::Real, eta::Real, g::Real, t::Real)
    return constant_discount(ramsey_rate(delta, eta, g), t)
end

function _normalise_weitzman_inputs(rates::AbstractVector{<:Real},
                                    weights::AbstractVector{<:Real})
    isempty(rates) && throw(ArgumentError("rates must not be empty"))
    length(rates) == length(weights) ||
        throw(ArgumentError("rates (length $(length(rates))) and weights (length $(length(weights))) must match"))
    rs = Float64.(rates)
    ws = Float64.(weights)
    all(isfinite, rs) || throw(ArgumentError("all rates must be finite"))
    (all(x -> isfinite(x) && x >= 0.0, ws) && sum(ws) > 0.0) ||
        throw(ArgumentError("weights must be finite, nonnegative, and have positive sum"))
    ws ./= sum(ws)
    return rs, ws
end

"""
    WeitzmanDiscount

Certainty-equivalent declining discount summary at horizon `t` returned by
[`weitzman_discount`](@ref) (Weitzman 1998, *JEEM* 36:201–208).

# Fields
- `t::Float64`: horizon.
- `factor::Float64`: certainty-equivalent discount factor `A(t) = ∑_k p_k exp(-r_k t)`.
- `forward_rate::Float64`: instantaneous certainty-equivalent forward rate
  `r_CE(t) = -A'(t) / A(t) = (∑_k p_k r_k exp(-r_k t)) / (∑_k p_k exp(-r_k t))`.
- `average_rate::Float64`: effective constant-equivalent yield rate `-log(A(t)) / t`
  (`∑_k p_k r_k` at `t = 0`).
- `min_rate::Float64`: lowest positive-weight rate `min_{p_k > 0} r_k` (the exact asymptotic
  limit `lim_{t -> ∞} r_CE(t)`).
- `expected_rate::Float64`: prior mean rate `∑_k p_k r_k = r_CE(0)`.
"""
struct WeitzmanDiscount
    t::Float64
    factor::Float64
    forward_rate::Float64
    average_rate::Float64
    min_rate::Float64
    expected_rate::Float64
end

"""
    weitzman_discount(rates::AbstractVector{<:Real}, weights::AbstractVector{<:Real},
                      t::Real) -> WeitzmanDiscount

Compute Weitzman (1998) certainty-equivalent declining discounting at horizon `t >= 0`
across persistent uncertain discount rates `rates` with probabilities `weights` (normalised
automatically). Uses log-sum-exp shifting by `r_min = minimum(r_k)` so `forward_rate` and
`average_rate` remain accurate without underflow even at millennial horizons `t >= 1000`.
"""
function weitzman_discount(rates::AbstractVector{<:Real},
                           weights::AbstractVector{<:Real},
                           t::Real)
    tf = Float64(t)
    (isfinite(tf) && tf >= 0.0) ||
        throw(ArgumentError("horizon t must be finite and nonnegative, got $t"))
    rs, ws = _normalise_weitzman_inputs(rates, weights)
    pos_idx = Int[k for k in eachindex(ws) if ws[k] > 0.0]
    r_min = minimum(rs[k] for k in pos_idx)
    r_mean = dot(ws, rs)

    # Shifted exponentials exp(-(r_k - r_min) * t) avoid underflow at large t.
    denom = 0.0
    numer = 0.0
    for k in pos_idx
        ek = ws[k] * exp(-(rs[k] - r_min) * tf)
        denom += ek
        numer += ek * rs[k]
    end
    factor = exp(-r_min * tf) * denom
    forward_rate = numer / denom
    average_rate = tf == 0.0 ? r_mean : r_min - log(denom) / tf
    return WeitzmanDiscount(tf, factor, forward_rate, average_rate, r_min, r_mean)
end

"""
    AbstractDiscountSchedule

Abstract supertype for callable discount schedules accepted by [`natural_capital_npv`](@ref):
[`ConstantDiscountSchedule`](@ref), [`HyperbolicDiscountSchedule`](@ref),
[`RamseyDiscountSchedule`](@ref), and [`WeitzmanSchedule`](@ref). Every concrete subtype
is callable as `schedule(t) -> Float64`.
"""
abstract type AbstractDiscountSchedule end

"""
    ConstantDiscountSchedule(rate; discrete = false, name = :constant)

Callable constant discount schedule wrapping [`constant_discount`](@ref).
"""
struct ConstantDiscountSchedule <: AbstractDiscountSchedule
    rate::Float64
    discrete::Bool
    name::Symbol
    function ConstantDiscountSchedule(rate::Real; discrete::Bool=false,
                                      name::Union{Symbol,AbstractString}=:constant)
        rf = Float64(rate)
        isfinite(rf) || throw(ArgumentError("rate must be finite, got $rate"))
        discrete && rf <= -1.0 &&
            throw(ArgumentError("discrete rate must exceed -1, got $rate"))
        return new(rf, discrete, Symbol(name))
    end
end
(s::ConstantDiscountSchedule)(t::Real) = constant_discount(s.rate, t; discrete=s.discrete)

"""
    HyperbolicDiscountSchedule(rate, curvature; name = :hyperbolic)

Callable generalised hyperbolic discount schedule wrapping [`hyperbolic_discount`](@ref).
"""
struct HyperbolicDiscountSchedule <: AbstractDiscountSchedule
    rate::Float64
    curvature::Float64
    name::Symbol
    function HyperbolicDiscountSchedule(rate::Real, curvature::Real;
                                        name::Union{Symbol,AbstractString}=:hyperbolic)
        rf, kf = Float64(rate), Float64(curvature)
        (isfinite(rf) && rf >= 0.0 && isfinite(kf) && kf >= 0.0) ||
            throw(ArgumentError("rate and curvature must be finite and nonnegative"))
        return new(rf, kf, Symbol(name))
    end
end
(s::HyperbolicDiscountSchedule)(t::Real) = hyperbolic_discount(s.rate, s.curvature, t)

"""
    RamseyDiscountSchedule(delta, eta, g; name = :ramsey)

Callable Ramsey (1928) discount schedule wrapping [`ramsey_discount`](@ref).
"""
struct RamseyDiscountSchedule <: AbstractDiscountSchedule
    delta::Float64
    eta::Float64
    g::Float64
    name::Symbol
    function RamseyDiscountSchedule(delta::Real, eta::Real, g::Real;
                                    name::Union{Symbol,AbstractString}=:ramsey)
        ramsey_rate(delta, eta, g)
        return new(Float64(delta), Float64(eta), Float64(g), Symbol(name))
    end
end
(s::RamseyDiscountSchedule)(t::Real) = ramsey_discount(s.delta, s.eta, s.g, t)

"""
    WeitzmanSchedule(rates, weights; name = :weitzman)

Callable Weitzman (1998) certainty-equivalent declining discount schedule wrapping
[`weitzman_discount`](@ref).
"""
struct WeitzmanSchedule <: AbstractDiscountSchedule
    rates::Vector{Float64}
    weights::Vector{Float64}
    name::Symbol
    function WeitzmanSchedule(rates::AbstractVector{<:Real},
                              weights::AbstractVector{<:Real};
                              name::Union{Symbol,AbstractString}=:weitzman)
        rs, ws = _normalise_weitzman_inputs(rates, weights)
        return new(rs, ws, Symbol(name))
    end
end
(s::WeitzmanSchedule)(t::Real) = weitzman_discount(s.rates, s.weights, t).factor

# ------------------------------------------------------------------------------
# Ecosystem Service Accounts & Natural Capital Net Present Value
# ------------------------------------------------------------------------------

const _VALID_SERVICE_CATEGORIES = (:provisioning, :regulating, :cultural, :supporting)

"""
    EcosystemServiceFlow(name, category, times, values; unit = "units/yr")

Immutable time series of a single ecosystem service flow for natural-capital accounting.

- `name::Symbol`: service identifier (for example `:fisheries`, `:blue_carbon`, `:storm_protection`).
- `category::Symbol`: one of `:provisioning`, `:regulating`, `:cultural`, or `:supporting`.
- `times::Vector{Float64}`: strictly increasing nonnegative time grid.
- `values::Vector{Float64}`: finite service flow values at each point of `times`.
- `unit::String`: physical or valuation unit label.
"""
struct EcosystemServiceFlow
    name::Symbol
    category::Symbol
    times::Vector{Float64}
    values::Vector{Float64}
    unit::String

    function EcosystemServiceFlow(name::Union{Symbol,AbstractString},
                                  category::Symbol,
                                  times::AbstractVector{<:Real},
                                  values::AbstractVector{<:Real};
                                  unit::AbstractString="units/yr")
        category in _VALID_SERVICE_CATEGORIES ||
            throw(ArgumentError("service category must be one of $_VALID_SERVICE_CATEGORIES, got :$category"))
        ts = Float64.(times)
        vs = Float64.(values)
        length(ts) == length(vs) ||
            throw(ArgumentError("times (length $(length(ts))) and values (length $(length(vs))) must match"))
        isempty(ts) &&
            throw(ArgumentError("EcosystemServiceFlow requires at least one time point"))
        all(x -> isfinite(x) && x >= 0.0, ts) ||
            throw(ArgumentError("times must be finite and nonnegative"))
        all(isfinite, vs) || throw(ArgumentError("service flow values must be finite"))
        for k in 2:length(ts)
            ts[k] > ts[k - 1] ||
                throw(ArgumentError("times must be strictly increasing"))
        end
        return new(Symbol(name), category, ts, vs, String(unit))
    end
end

"""
    EcosystemServiceAccount(flows; name = :ecosystem_account)

Immutable natural-capital account aggregating multiple [`EcosystemServiceFlow`](@ref)
streams on a common time grid.
"""
struct EcosystemServiceAccount
    name::Symbol
    flows::Vector{EcosystemServiceFlow}
    times::Vector{Float64}

    function EcosystemServiceAccount(flows::AbstractVector{EcosystemServiceFlow};
                                     name::Union{Symbol,AbstractString}=:ecosystem_account)
        fs = collect(EcosystemServiceFlow, flows)
        isempty(fs) &&
            throw(ArgumentError("EcosystemServiceAccount requires at least one EcosystemServiceFlow"))
        snames = Symbol[f.name for f in fs]
        allunique(snames) ||
            throw(ArgumentError("service names in EcosystemServiceAccount must be distinct: $snames"))
        ref_t = copy(fs[1].times)
        for f in fs
            f.times == ref_t ||
                throw(ArgumentError("service :$(f.name) has a different time grid from :$(fs[1].name)"))
        end
        return new(Symbol(name), fs, ref_t)
    end
end

"""
    NaturalCapitalValuation

Discounted net present value summary returned by [`natural_capital_npv`](@ref).

# Fields
- `account_name::Symbol`: originating account name.
- `schedule_name::Symbol`: discount schedule identifier.
- `service_names::Vector{Symbol}`: ecosystem service names.
- `categories::Vector{Symbol}`: ecosystem service categories.
- `service_npvs::Vector{Float64}`: discounted NPV per service.
- `category_npvs::Dict{Symbol,Float64}`: discounted NPV aggregated by category
  (`:provisioning`, `:regulating`, `:cultural`, `:supporting`).
- `total_npv::Float64`: sum of discounted service NPVs.
- `times::Vector{Float64}`: evaluation time grid.
- `discount_factors::Vector{Float64}`: discount factor `D(t)` evaluated on `times`.
- `discounted_flows::Matrix{Float64}`: `length(times) × n_services` discounted flow matrix.
"""
struct NaturalCapitalValuation
    account_name::Symbol
    schedule_name::Symbol
    service_names::Vector{Symbol}
    categories::Vector{Symbol}
    service_npvs::Vector{Float64}
    category_npvs::Dict{Symbol,Float64}
    total_npv::Float64
    times::Vector{Float64}
    discount_factors::Vector{Float64}
    discounted_flows::Matrix{Float64}
end

function _integrate_flow(times::Vector{Float64}, y::AbstractVector{Float64},
                         quadrature::Symbol)
    n = length(times)
    if quadrature === :discrete || n == 1
        return sum(y)
    elseif quadrature === :trapezoidal
        acc = 0.0
        for k in 1:(n - 1)
            acc += 0.5 * (times[k + 1] - times[k]) * (y[k] + y[k + 1])
        end
        return acc
    end
    return throw(ArgumentError("quadrature must be :trapezoidal or :discrete, got :$quadrature"))
end

"""
    natural_capital_npv(account::EcosystemServiceAccount, schedule;
                        quadrature = :trapezoidal) -> NaturalCapitalValuation

Evaluate the discounted net present value of all provisioning, regulating, cultural, and
supporting ecosystem service streams in `account` under `schedule`, where `schedule` is:

- a constant continuous discount rate `r::Real`,
- an [`AbstractDiscountSchedule`](@ref) ([`ConstantDiscountSchedule`](@ref),
  [`WeitzmanSchedule`](@ref), [`RamseyDiscountSchedule`](@ref),
  [`HyperbolicDiscountSchedule`](@ref)), or
- any callable `df(t) -> Real` returning a nonnegative discount factor at time `t`.

Use `quadrature = :trapezoidal` (default) for continuous-time flow integrals or
`quadrature = :discrete` for discrete annual sums.
"""
function natural_capital_npv(account::EcosystemServiceAccount, schedule;
                             quadrature::Symbol=:trapezoidal)
    quadrature in (:trapezoidal, :discrete) ||
        throw(ArgumentError("quadrature must be :trapezoidal or :discrete, got :$quadrature"))
    sched_fn, sched_name = if schedule isa Real
        s = ConstantDiscountSchedule(schedule)
        (s, Symbol("constant_", round(Float64(schedule); digits=4)))
    elseif schedule isa AbstractDiscountSchedule
        (schedule, schedule.name)
    else
        (schedule, :custom)
    end

    ts = account.times
    nt = length(ts)
    ns = length(account.flows)
    dfs = Float64[Float64(sched_fn(t)) for t in ts]
    all(x -> isfinite(x) && x >= 0.0, dfs) ||
        throw(ArgumentError("discount schedule produced negative or non-finite discount factor"))

    disc_mat = Matrix{Float64}(undef, nt, ns)
    snames = Vector{Symbol}(undef, ns)
    cats = Vector{Symbol}(undef, ns)
    s_npvs = Vector{Float64}(undef, ns)
    cat_npvs = Dict{Symbol,Float64}(c => 0.0 for c in _VALID_SERVICE_CATEGORIES)

    for j in 1:ns
        fl = account.flows[j]
        snames[j] = fl.name
        cats[j] = fl.category
        for k in 1:nt
            disc_mat[k, j] = dfs[k] * fl.values[k]
        end
        npv_j = _integrate_flow(ts, view(disc_mat, :, j), quadrature)
        s_npvs[j] = npv_j
        cat_npvs[fl.category] += npv_j
    end

    return NaturalCapitalValuation(account.name, sched_name, snames, cats, s_npvs,
                                   cat_npvs, sum(s_npvs), copy(ts), dfs, disc_mat)
end
