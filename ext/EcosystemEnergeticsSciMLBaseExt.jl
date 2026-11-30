module EcosystemEnergeticsSciMLBaseExt

using EcosystemEnergetics: EcosystemEnergetics, EcosimModel, GUTSModel, LoladzeModel,
                           NPZDModel, StandardDEB, deb_rhs, ecosim_rhs, guts_rhs,
                           loladze_rhs, npzd_rhs
using SciMLBase: SciMLBase

function _ecosim_iip!(du, u, p, t)
    du .= ecosim_rhs(p, u, t)
    return nothing
end

function _npzd_iip!(du, u, p, t)
    du .= npzd_rhs(p, u, t)
    return nothing
end

function _loladze_iip!(du, u, p, t)
    du .= loladze_rhs(p, u, t)
    return nothing
end

function _deb_iip!(du, u, p, t)
    du .= deb_rhs(p, u, t)
    return nothing
end

function _guts_iip!(du, u, p, t)
    model, conc = p
    du .= guts_rhs(model, u, t; concentration=conc)
    return nothing
end

function _to_ode_problem(model::EcosimModel;
                         tspan::Union{Nothing,Tuple{Real,Real}}=nothing,
                         u0::Union{Nothing,AbstractVector{<:Real}}=nothing)
    ts = tspan === nothing ? (0.0, 50.0) : (Float64(tspan[1]), Float64(tspan[2]))
    init = u0 === nothing ? copy(model.initial_biomass) : Float64.(u0)
    return SciMLBase.ODEProblem(_ecosim_iip!, init, ts, model)
end

function _to_ode_problem(model::NPZDModel;
                         tspan::Union{Nothing,Tuple{Real,Real}}=nothing,
                         u0::Union{Nothing,AbstractVector{<:Real}}=nothing)
    ts = tspan === nothing ? (0.0, 200.0) : (Float64(tspan[1]), Float64(tspan[2]))
    init = u0 === nothing ? copy(model.initial_state) : Float64.(u0)
    return SciMLBase.ODEProblem(_npzd_iip!, init, ts, model)
end

function _to_ode_problem(model::LoladzeModel;
                         tspan::Union{Nothing,Tuple{Real,Real}}=nothing,
                         u0::Union{Nothing,AbstractVector{<:Real}}=nothing)
    ts = tspan === nothing ? (0.0, 400.0) : (Float64(tspan[1]), Float64(tspan[2]))
    init = u0 === nothing ? copy(model.initial_state) : Float64.(u0)
    return SciMLBase.ODEProblem(_loladze_iip!, init, ts, model)
end

function _to_ode_problem(model::StandardDEB;
                         tspan::Union{Nothing,Tuple{Real,Real}}=nothing,
                         u0::Union{Nothing,AbstractVector{<:Real}}=nothing)
    ts = tspan === nothing ? (0.0, 300.0) : (Float64(tspan[1]), Float64(tspan[2]))
    init = u0 === nothing ? copy(model.initial_state) : Float64.(u0)
    return SciMLBase.ODEProblem(_deb_iip!, init, ts, model)
end

function _to_ode_problem(model::GUTSModel;
                         tspan::Union{Nothing,Tuple{Real,Real}}=nothing,
                         u0::Union{Nothing,AbstractVector{<:Real}}=nothing,
                         concentration=model.default_concentration)
    ts = tspan === nothing ? (0.0, 10.0) : (Float64(tspan[1]), Float64(tspan[2]))
    init = u0 === nothing ? Float64[0.0, 0.0] : Float64.(u0)
    return SciMLBase.ODEProblem(_guts_iip!, init, ts, (model, concentration))
end

end # module EcosystemEnergeticsSciMLBaseExt
