# Typed domain exceptions for EcosystemEnergetics.

"""
    EnergeticsError <: Exception

Abstract root exception type for domain errors raised by `EcosystemEnergetics`. Concrete
subtypes are [`MassBalanceError`](@ref), [`StoichiometryError`](@ref),
[`ThermodynamicError`](@ref), and [`MissingEnergeticsExtensionError`](@ref).
"""
abstract type EnergeticsError <: Exception end

"""
    MassBalanceError(message; groups = Symbol[])

Raised when an Ecopath food-web model or ecological flow network violates steady-state mass
conservation (for example `EE > 1`, nonpositive solved biomass, singular or underdetermined
mass-balance system, or an infeasible rebalancing programme). Carries the offending group
names in `groups`.
"""
struct MassBalanceError <: EnergeticsError
    message::String
    groups::Vector{Symbol}
    function MassBalanceError(
            message::AbstractString;
            groups::AbstractVector{Symbol} = Symbol[]
        )
        return new(String(message), collect(Symbol, groups))
    end
end

function Base.showerror(io::IO, e::MassBalanceError)
    print(io, "MassBalanceError: ", e.message)
    if !isempty(e.groups)
        print(io, " (groups: ", join(string.(e.groups), ", "), ")")
    end
    return nothing
end

"""
    StoichiometryError(message; parameter = :unknown)

Raised when an elemental stoichiometry, biogeochemical NPZD, or Loladze–Kuang–Elser model
violates physical stoichiometric bounds (such as invalid elemental quotas `q`, `theta`, or
insufficient total phosphorus `P_total` for the initial grazer biomass).
"""
struct StoichiometryError <: EnergeticsError
    message::String
    parameter::Symbol
    function StoichiometryError(message::AbstractString; parameter::Symbol = :unknown)
        return new(String(message), parameter)
    end
end

function Base.showerror(io::IO, e::StoichiometryError)
    print(io, "StoichiometryError: ", e.message)
    if e.parameter !== :unknown
        print(io, " (parameter: ", e.parameter, ")")
    end
    return nothing
end

"""
    ThermodynamicError(message; groups = Symbol[])

Raised when a food-web or bioenergetic specification violates thermodynamic energy
constraints (for example consumer gross food conversion efficiency `GE = P/Q >= 1`, negative
respiration `R = Q(1 - GS) - P < 0`, or invalid Dynamic Energy Budget allocation parameters).
"""
struct ThermodynamicError <: EnergeticsError
    message::String
    groups::Vector{Symbol}
    function ThermodynamicError(
            message::AbstractString;
            groups::AbstractVector{Symbol} = Symbol[]
        )
        return new(String(message), collect(Symbol, groups))
    end
end

function Base.showerror(io::IO, e::ThermodynamicError)
    print(io, "ThermodynamicError: ", e.message)
    if !isempty(e.groups)
        print(io, " (groups: ", join(string.(e.groups), ", "), ")")
    end
    return nothing
end

"""
    MissingEnergeticsExtensionError(operation::Symbol, package::Symbol)

Raised when an optional weak-dependency extension entry point (`operation`) is called before
its companion `package` (`DecisionAnalysis`, `AdaptiveManagement`, `ResilienceCore`, or
`SciMLBase`) has been loaded via `using <package>`.
"""
struct MissingEnergeticsExtensionError <: EnergeticsError
    operation::Symbol
    package::Symbol
end

function Base.showerror(io::IO, e::MissingEnergeticsExtensionError)
    print(
        io, "MissingEnergeticsExtensionError: `", e.operation,
        "` requires the weak-dependency package `", e.package, "`; run `using ",
        e.package, "` first."
    )
    return nothing
end
