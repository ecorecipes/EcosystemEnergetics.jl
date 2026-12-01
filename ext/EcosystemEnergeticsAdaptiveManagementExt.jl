module EcosystemEnergeticsAdaptiveManagementExt

using AdaptiveManagement: AdaptiveManagement, OperatingModel
using EcosystemEnergetics: EcosystemEnergetics, EcosimModel, ecosim_rhs, with_parameters
using Random: AbstractRNG

struct _EcosimMSEStepper{M<:EcosimModel}
    base_model::M
    target_idx::Int
    fleet_idx::Int
    dt::Float64
    n_substeps::Int
    max_effort::Float64
end

function (s::_EcosimMSEStepper)(state::AbstractVector{<:Real}, realized_catch::Float64,
                                p, rng::AbstractRNG)
    _ = rng
    m = (p isa NamedTuple && !isempty(p)) ? with_parameters(s.base_model, p) : s.base_model
    u = Float64.(state)
    nf = length(m.fleet_names)
    fe = ones(Float64, nf)

    # Convert realized annual catch target on target_group into an effective fleet effort multiplier.
    f_base = m.fishing_mortality[s.target_idx, s.fleet_idx]
    b_target = max(u[s.target_idx], 1e-12)
    if f_base > 0.0
        eff_rate = (realized_catch / s.dt) / (f_base * b_target)
        fe[s.fleet_idx] = clamp(eff_rate, 0.0, s.max_effort)
    else
        fe[s.fleet_idx] = 0.0
    end

    n_sub = max(s.n_substeps, EcosystemEnergetics._ecosim_cfl_substeps(m, s.dt))
    h = s.dt / n_sub
    t = 0.0
    for _ in 1:n_sub
        k1 = ecosim_rhs(m, u, t; fleet_effort=fe)
        u2 = max.(0.0, u .+ (0.5 * h) .* k1)
        k2 = ecosim_rhs(m, u2, t + 0.5 * h; fleet_effort=fe)
        u3 = max.(0.0, u .+ (0.5 * h) .* k2)
        k3 = ecosim_rhs(m, u3, t + 0.5 * h; fleet_effort=fe)
        u4 = max.(0.0, u .+ h .* k3)
        k4 = ecosim_rhs(m, u4, t + h; fleet_effort=fe)
        u = max.(0.0, u .+ (h / 6.0) .* (k1 .+ 2.0 .* k2 .+ 2.0 .* k3 .+ k4))
        t += h
    end
    return u
end

struct _GroupBiomassExtractor
    idx::Int
end
(g::_GroupBiomassExtractor)(state::AbstractVector{<:Real}) = Float64(state[g.idx])

function _ecosim_operating_model(model::EcosimModel;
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
    n = length(model.names)
    nf = length(model.fleet_names)
    nf >= 1 ||
        throw(ArgumentError("ecosim_operating_model requires at least one fishing fleet in model"))
    (1 <= fleet_index <= nf) ||
        throw(ArgumentError("fleet_index $fleet_index out of range 1:$nf"))
    dt > 0 || throw(ArgumentError("dt must be positive, got $dt"))
    n_substeps >= 1 || throw(ArgumentError("n_substeps must be >= 1, got $n_substeps"))
    max_effort > 0 || throw(ArgumentError("max_effort must be positive, got $max_effort"))

    tidx = if target_group isa Symbol
        idx = findfirst(==(target_group), model.names)
        idx === nothing &&
            throw(ArgumentError("unknown target_group :$target_group; available $(model.names)"))
        idx
    else
        i = Int(target_group)
        (1 <= i <= n) || throw(ArgumentError("target_group index $i out of range 1:$n"))
        i
    end

    b0_t = model.initial_biomass[tidx]
    bmsy_val = b_msy === nothing ? b0_t : Float64(b_msy)
    blim_val = b_lim === nothing ? 0.3 * bmsy_val : Float64(b_lim)
    col_val = collapse_threshold === nothing ? 0.1 * bmsy_val : Float64(collapse_threshold)
    p_use = params === nothing ? (;) : params

    stepper = _EcosimMSEStepper(model, tidx, Int(fleet_index), Float64(dt),
                                Int(n_substeps), Float64(max_effort))
    return OperatingModel(; name,
                          step=stepper,
                          initial_state=copy(model.initial_biomass),
                          params=p_use,
                          model_weights=model_weights,
                          b_msy=bmsy_val,
                          b_lim=blim_val,
                          collapse_threshold=col_val,
                          biomass_fn=_GroupBiomassExtractor(tidx))
end

end # module EcosystemEnergeticsAdaptiveManagementExt
