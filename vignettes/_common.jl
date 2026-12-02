# Shared presentation helpers for EcosystemEnergetics.jl vignettes: plot defaults and
# compact Markdown summary tables. Nothing here computes a scientific result; every number
# comes directly from EcosystemEnergetics and its weak-dependency extensions.

using Markdown: Markdown
using Plots: Plots

ENV["GKSwstype"] = get(ENV, "GKSwstype", "100")   # GR without a display
Plots.default(;
    size = (640, 380), dpi = 200, legend = :outertopright, framestyle = :box,
    titlefontsize = 11, guidefontsize = 10, tickfontsize = 9, legendfontsize = 9,
    left_margin = 4Plots.mm, bottom_margin = 4Plots.mm, linewidth = 2
)

fmt(x::Bool; digits = 3) = x ? "yes" : "-"
fmt(x::Integer; digits = 3) = string(x)
function fmt(x::AbstractFloat; digits = 3)
    isfinite(x) || return string(x)
    r = round(x; digits)
    return r == round(r) && abs(r) < 1.0e12 ? string(Int(round(r))) : string(r)
end
fmt(x::Symbol; digits = 3) = "`" * String(x) * "`"
fmt(::Nothing; digits = 3) = "none"
fmt(x; digits = 3) = string(x)

function md_table(header, rows; digits = 3)
    cell(x) = x isa AbstractString ? x : fmt(x; digits)
    io = IOBuffer()
    println(io, "| ", join(cell.(header), " | "), " |")
    println(io, "|:--", repeat("|--:", length(header) - 1), "|")
    for r in rows
        println(io, "| ", join(cell.(r), " | "), " |")
    end
    return Markdown.parse(String(take!(io)))
end

function labelled_table(corner, row_labels, column_labels, M::AbstractMatrix; digits = 3)
    return md_table(
        vcat(corner, collect(column_labels)),
        [vcat(row_labels[i], collect(M[i, :])) for i in axes(M, 1)]; digits
    )
end

struct PNGFigure{P}
    plot::P
end
png_figure(plot) = PNGFigure(plot)
Base.show(io::IO, m::MIME"image/png", f::PNGFigure) = show(io, m, f.plot)
Base.show(io::IO, ::MIME"text/plain", ::PNGFigure) = print(io, "figure")
