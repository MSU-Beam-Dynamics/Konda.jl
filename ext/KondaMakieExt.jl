module KondaMakieExt

# Makie rendering of Konda's plot-ready results (src/plotdata.jl).
#
#   plot(x)              a figure with labelled axes and a legend
#   plot(fig[i, j], x)   the same layout inside an existing figure
#   plot!(ax, x)         one panel of it drawn into an existing axis
#
# `convert_arguments` turns each result into a SpecApi layout, so Makie builds
# the axes itself and any backend (CairoMakie, GLMakie, WGLMakie) can draw it.

using Konda
using Konda: AmplitudeScan, PhasePortrait, TuneDiagram, ActionAngle,
             _method_color, _method_label, _subscript
using Makie
const S = Makie.SpecApi

const KondaPlot = Union{AmplitudeScan,PhasePortrait,TuneDiagram,ActionAngle}

# One axis of a figure: its attributes and the plots in it. For example
#
#     Panel(Dict{Symbol,Any}(:xlabel => "angle θ₁", :ylabel => "J₁ / ⟨J₁⟩ − 1"),
#           Makie.PlotSpec[S.Scatter(θ, deviation; color=_color(:koopman))])
struct Panel
    axis::Dict{Symbol,Any}             # Axis attributes: labels, scales, limits, ticks
    plots::Vector{Makie.PlotSpec}      # plots drawn in this axis
end

# A whole figure: panels on a grid, legend entries, an optional colour bar.
# Each `_layout(result)` returns one, and `_gridspec` turns it into the
# S.GridLayout that `plot` draws. For example, one panel with a legend below:
#
#     L = FigureLayout(reshape([panel], 1, 1),
#                      [(_marker_element(_color(:koopman)), "Koopman")],
#                      :bottom, nothing, false)
#     _gridspec(L)
struct FigureLayout
    panels::Matrix{Panel}              # panels on the figure grid
    legend::Vector{Tuple{Any,String}}  # (legend element, label) pairs
    legend_side::Symbol                # :bottom or :right
    colorbar::Union{Nothing,Makie.BlockSpec}  # colour bar for the angle, or nothing
    linkx::Bool                        # link the x axes of all panels
end

_ink() = try
    Makie.to_color(Makie.to_value(Makie.theme(:textcolor)))
catch
    Makie.to_color(:black)
end

_color(m::Symbol) = m === :tracking ? _ink() : Makie.to_color(_method_color(m))
_linestyle(m::Symbol) = m === :normal_form ? :dash : :solid

_line_element(m::Symbol; linewidth=2) =
    LineElement(color=_color(m), linestyle=_linestyle(m), linewidth=linewidth)
_marker_element(color; marker=:circle, markersize=8) =
    MarkerElement(color=color, marker=marker, markersize=markersize, strokewidth=0)

_positive(v) = [isfinite(x) && x > 0 ? x : NaN for x in v]   # for log axes

# whole decades on a log axis (10⁻¹², 10⁻⁹, …), at most about six of them
const _SUPERSCRIPT = Dict(zip("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
function _decade_ticks(vmin, vmax)
    a, b = ceil(Int, log10(vmin)), floor(Int, log10(vmax))
    b < a && return Makie.get_ticks(Makie.automatic, log10, Makie.automatic, vmin, vmax)
    ks = a:max(1, cld(b - a, 5)):b
    return 10.0 .^ ks, ["10" * map(c -> _SUPERSCRIPT[c], string(k)) for k in ks]
end

# positive limits for a log axis, a factor 2 beyond the data; a log axis without
# data would otherwise fall back to the invalid (0, 10)
function _loglimits(vs...)
    v = [x for w in vs for x in w if isfinite(x) && x > 0]
    isempty(v) && return (1e-16, 1.0)
    lo, hi = extrema(v)
    return (lo / 2, 2hi)
end

function _xlimits(v)
    f = filter(isfinite, v)
    isempty(f) && return nothing
    lo, hi = extrema(f)
    return hi > lo ? (lo, hi) : nothing
end

# ---------------------------------------------------------------------------
# Panels of each result

function _layout(s::AmplitudeScan)
    nd = length(s.linear_tunes)
    a = s.amplitude
    xlabel = Konda._amplitude_label(s)
    xl = _xlimits(a)
    has_nf = any(isfinite, s.normal_form)
    has_tr = any(isfinite, s.tracking)
    panels = Matrix{Panel}(undef, 2, nd)
    for j in 1:nd
        tp = Makie.PlotSpec[S.HLines(s.linear_tunes[j]; color=_color(:linear), linewidth=1)]
        push!(tp, S.Lines(a, s.koopman[:, j]; color=_color(:koopman), linewidth=2))
        has_nf && push!(tp, S.Lines(a, s.normal_form[:, j]; color=_color(:normal_form),
                                    linestyle=:dash, linewidth=2))
        has_tr && push!(tp, S.Scatter(a, s.tracking[:, j]; color=_color(:tracking),
                                      markersize=8, strokewidth=0))
        # the x label is kept (for `plot!` into a lone axis) but shown only below
        tax = Dict{Symbol,Any}(:xlabel => xlabel, :xlabelvisible => false,
                               :ylabel => "ν" * _subscript(j), :xticklabelsvisible => false,
                               :limits => (xl, nothing))
        nd > 1 && (tax[:title] = "degree of freedom $j")
        panels[1, j] = Panel(tax, tp)

        fp = Makie.PlotSpec[S.Lines(a, _positive(s.fluctuation_linear[:, j]);
                                    color=_color(:linear), linewidth=2),
                            S.Lines(a, _positive(s.fluctuation_koopman[:, j]);
                                    color=_color(:koopman), linewidth=2)]
        has_nf && push!(fp, S.Lines(a, _positive(s.fluctuation_normal_form[:, j]);
                                    color=_color(:normal_form), linestyle=:dash, linewidth=2))
        fax = Dict{Symbol,Any}(:xlabel => xlabel, :ylabel => "invariant fluctuation",
                               :yscale => log10, :yticks => _decade_ticks,
                               :limits => (xl, _loglimits(s.fluctuation_linear[:, j],
                                                          s.fluctuation_koopman[:, j],
                                                          s.fluctuation_normal_form[:, j])))
        panels[2, j] = Panel(fax, fp)
    end
    legend = Tuple{Any,String}[(_line_element(:linear), "linear"),
                               (_line_element(:koopman), "Koopman")]
    has_nf && push!(legend, (_line_element(:normal_form), "normal form"))
    has_tr && push!(legend, (_marker_element(_color(:tracking)), _method_label(:tracking)))
    return FigureLayout(panels, legend, :bottom, nothing, true)
end

function _layout(pp::PhasePortrait)
    j = pp.plane
    plots = Makie.PlotSpec[]
    colorbar = nothing
    if !isempty(pp.angle)
        hm = S.Heatmap(pp.x, pp.p, pp.angle; colormap=:twilight, colorrange=(-π, π))
        push!(plots, hm)
        colorbar = S.Colorbar(hm; label="angle", ticks=([-π, 0, π], ["−π", "0", "π"]))
    end
    legend = Tuple{Any,String}[]
    if !isempty(pp.orbits)
        pts = reduce(vcat, pp.orbits)
        push!(plots, S.Scatter(pts[:, 1], pts[:, 2]; color=_color(:tracking),
                               markersize=3, strokewidth=0))
        push!(legend, (_marker_element(_color(:tracking); markersize=6), "tracking"))
    end
    if !isempty(pp.levels)
        # over the angle, a white halo keeps the contours legible on any colour
        isempty(pp.angle) || push!(plots, S.Contour(pp.x, pp.p, pp.values; levels=pp.levels,
                                                    color=:white, linewidth=4))
        push!(plots, S.Contour(pp.x, pp.p, pp.values; levels=pp.levels,
                               color=_color(:koopman), linewidth=1.5))
        push!(legend, (_line_element(:koopman; linewidth=1.5), pp.label))
    end
    ax = Dict{Symbol,Any}(:xlabel => "x" * _subscript(j), :ylabel => "p" * _subscript(j),
                          :limits => (extrema(pp.x), extrema(pp.p)))
    return FigureLayout(reshape([Panel(ax, plots)], 1, 1), legend, :bottom, colorbar, false)
end

function _order_style(order, max_order)
    st = Konda._order_style(order, max_order)
    return (color=Makie.to_color(st.color), linewidth=st.linewidth)
end

function _layout(td::TuneDiagram)
    plots = Makie.PlotSpec[]
    legend = Tuple{Any,String}[]
    orders = sort!(unique(l.order for l in td.lines))
    for ord in reverse(orders)                       # low orders on top
        pts = Makie.Point2d[]
        for l in td.lines
            l.order == ord || continue
            push!(pts, Makie.Point2d(l.x[1], l.y[1]), Makie.Point2d(l.x[2], l.y[2]))
        end
        st = _order_style(ord, td.max_order)
        push!(plots, S.LineSegments(pts; color=st.color, linewidth=st.linewidth))
    end
    seen = Set{Symbol}()
    for fp in Konda._draw_order(td.footprints)
        m = fp.method
        c = m === :footprint ? _color(:koopman) : _color(m)
        if m === :tracking
            push!(plots, S.Scatter(fp.tunes[:, 1], fp.tunes[:, 2]; color=c, markersize=5,
                                   strokewidth=0))
            m in seen || push!(legend, (_marker_element(c; markersize=6), _method_label(m)))
        else
            push!(plots, S.ScatterLines(fp.tunes[:, 1], fp.tunes[:, 2]; color=c,
                                        linestyle=_linestyle(m), linewidth=1.5, markersize=6))
            m in seen || push!(legend, ([LineElement(color=c, linestyle=_linestyle(m)),
                                         _marker_element(c; markersize=6)],
                                        m === :footprint ? "footprint" : _method_label(m)))
        end
        push!(seen, m)
    end
    push!(plots, S.Scatter([td.tunes[1]], [td.tunes[2]]; marker=:xcross, markersize=16,
                           color=_ink(), strokecolor=:white, strokewidth=1.5))
    pushfirst!(legend, (_marker_element(_ink(); marker=:xcross, markersize=12), "working point"))
    for ord in orders
        st = _order_style(ord, td.max_order)
        push!(legend, (LineElement(color=st.color, linewidth=st.linewidth), "order $ord"))
    end
    ax = Dict{Symbol,Any}(:xlabel => "ν₁", :ylabel => "ν₂", :limits => (td.xlims, td.ylims),
                          :aspect => DataAspect())
    return FigureLayout(reshape([Panel(ax, plots)], 1, 1), legend, :right, nothing, false)
end

function _layout(aa::ActionAngle)
    plots = Makie.PlotSpec[]
    legend = Tuple{Any,String}[]
    for s in Konda._draw_order(aa.series)
        push!(plots, S.Scatter(s.angle, s.deviation; color=_color(s.method),
                               markersize=Konda._series_markersize(s.method), strokewidth=0))
        push!(legend, (_marker_element(_color(s.method)), _method_label(s.method)))
    end
    j = _subscript(aa.plane)
    ax = Dict{Symbol,Any}(:xlabel => "angle θ" * j, :ylabel => "J$j / ⟨J$j⟩ − 1",
                          :limits => ((-π, π), nothing),
                          :xticks => ([-π, -π / 2, 0, π / 2, π], ["−π", "−π/2", "0", "π/2", "π"]))
    return FigureLayout(reshape([Panel(ax, plots)], 1, 1), legend, :bottom, nothing, false)
end

# ---------------------------------------------------------------------------
# Assembly

function _gridspec(L::FigureLayout)
    nr, nc = size(L.panels)
    axes = [S.Axis(; plots=p.plots, pairs(p.axis)...) for p in L.panels]
    content = Pair[(i, j) => axes[i, j] for j in 1:nc for i in 1:nr]
    ncol = nc
    if L.colorbar !== nothing
        push!(content, (1:nr, nc + 1) => L.colorbar)
        ncol += 1
    end
    if !isempty(L.legend)
        elements = [e for (e, _) in L.legend]
        labels = [l for (_, l) in L.legend]
        if L.legend_side === :right
            push!(content, (1:nr, ncol + 1) => S.Legend(elements, labels; framevisible=false))
        else
            push!(content, (nr + 1, 1:ncol) => S.Legend(elements, labels; orientation=:horizontal,
                                                        framevisible=false, tellwidth=false,
                                                        tellheight=true))
        end
    end
    links = L.linkx && length(axes) > 1 ? vec(axes) : Makie.BlockSpec[]
    return S.GridLayout(content; xaxislinks=links)
end

Makie.convert_arguments(::Type{<:Makie.AbstractPlot}, x::KondaPlot) = _gridspec(_layout(x))

"""
    plot!(ax::Makie.Axis, x; panel=1)

Draw one panel of a Konda result into an existing axis: the only panel of a
`PhasePortrait`, `TuneDiagram` or `ActionAngle`; for an `AmplitudeScan`,
`panel = (row, column)` or a linear index into its grid of panels (row 1 the
tunes, row 2 the invariant fluctuation, one column per degree of freedom).
Axis labels are set when the axis has none, and the log scale of the
fluctuation panel when the axis is still linear.
"""
function Makie.plot!(ax::Makie.Axis, x::KondaPlot; panel=1)
    p = _layout(x).panels[panel...]
    for k in (:xlabel, :ylabel)
        haskey(p.axis, k) && isempty(Makie.to_value(getproperty(ax, k))) &&
            setproperty!(ax, k, p.axis[k])
    end
    if haskey(p.axis, :yscale) && Makie.to_value(ax.yscale) === identity
        ax.limits = p.axis[:limits]              # valid on the log scale
        ax.yscale = p.axis[:yscale]
        ax.yticks = p.axis[:yticks]
    end
    return plot!(ax, p.plots)
end

end # module
