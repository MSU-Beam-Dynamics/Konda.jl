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
using Konda: AmplitudeScan, PhasePortrait, TuneDiagram, WorkingPointDiagram, ActionAngle,
             FrequencyMap, OrbitView, PoincareSection, _method_color, _method_label, _subscript,
             _coordinate_name
using Makie
const S = Makie.SpecApi

# results drawn in 2-D axes, and all of them
const KondaPlot2D = Union{AmplitudeScan,PhasePortrait,TuneDiagram,WorkingPointDiagram,ActionAngle,
                          FrequencyMap,PoincareSection}
const KondaPlot = Union{KondaPlot2D,OrbitView}

# One axis of a figure: its attributes and the plots in it. For example
#
#     Panel(Dict{Symbol,Any}(:xlabel => "angle θ₁", :ylabel => "J₁ / ⟨J₁⟩ − 1"),
#           Makie.PlotSpec[S.Scatter(θ, deviation; color=_color(:koopman))])
struct Panel
    axis::Dict{Symbol,Any}             # Axis attributes: labels, scales, limits, ticks
    plots::Vector{Makie.PlotSpec}      # plots drawn in this axis
    axis3::Bool                        # an Axis3 (3-D) rather than an Axis
end
Panel(axis, plots) = Panel(axis, plots, false)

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
    colorbar::Union{Nothing,Makie.BlockSpec}  # colour bar (angle, distance), or nothing
    linkx::Bool                        # link the x axes of all panels
    legend_columns::Int                # 1: one row (:bottom) or column (:right); more: that many columns, filled row by row
end
FigureLayout(panels, legend, side, colorbar, linkx) =
    FigureLayout(panels, legend, side, colorbar, linkx, 1)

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

# resonance lines, one LineSegments per order, low orders drawn on top
function _resonance_plots(lines, max_order)
    plots = Makie.PlotSpec[]
    for ord in reverse(sort!(unique(l.order for l in lines)))
        pts = Makie.Point2d[]
        for l in lines
            l.order == ord || continue
            push!(pts, Makie.Point2d(l.x[1], l.y[1]), Makie.Point2d(l.x[2], l.y[2]))
        end
        st = _order_style(ord, max_order)
        push!(plots, S.LineSegments(pts; color=st.color, linewidth=st.linewidth))
    end
    return plots
end

function _order_legend(orders, max_order)
    return Tuple{Any,String}[(LineElement(color=st.color, linewidth=st.linewidth), "order $ord")
                             for ord in orders for st in (_order_style(ord, max_order),)]
end

_working_point_plot(x, y) = S.Scatter([x], [y]; marker=:xcross, markersize=16, color=_ink(),
                                      strokecolor=:white, strokewidth=1.5)
_working_point_entry() = (_marker_element(_ink(); marker=:xcross, markersize=12), "working point")

function _layout(td::TuneDiagram)
    plots = _resonance_plots(td.lines, td.max_order)
    legend = Tuple{Any,String}[]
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
    push!(plots, _working_point_plot(td.tunes[1], td.tunes[2]))
    pushfirst!(legend, _working_point_entry())
    append!(legend, _order_legend(sort!(unique(l.order for l in td.lines)), td.max_order))
    ax = Dict{Symbol,Any}(:xlabel => "ν₁", :ylabel => "ν₂", :limits => (td.xlims, td.ylims),
                          :aspect => DataAspect())
    return FigureLayout(reshape([Panel(ax, plots)], 1, 1), legend, :right, nothing, false)
end

# Dashed lines from the working point to the nearest resonances, and a white
# disc with the number of each resonance at `marks` (by default the ends of the
# lines); the legend entries key the numbers to the resonances and distances.
function _nearest_plots(wp, ends, marks=ends)
    isempty(ends) && return Makie.PlotSpec[]
    segs = [p for q in ends for p in (Makie.Point2d(wp...), Makie.Point2d(q...))]
    xs, ys = first.(marks), last.(marks)
    return Makie.PlotSpec[S.LineSegments(segs; color=_ink(), linestyle=:dash, linewidth=1.25),
                          S.Scatter(xs, ys; marker=:circle, markersize=17, color=:white,
                                    strokecolor=_ink(), strokewidth=1),
                          S.Text(xs, ys; text=string.(eachindex(ends)), align=(:center, :center),
                                 fontsize=10, color=_ink())]
end

function _nearest_legend(nearest)
    disc = MarkerElement(marker=:circle, markersize=15, color=:white, strokecolor=_ink(),
                         strokewidth=1)
    return Tuple{Any,String}[i <= 9 ?
        ([disc, MarkerElement(marker=Char('0' + i), markersize=8, color=_ink())],
         Konda._near_label(r)) :
        (disc, "$i: " * Konda._near_label(r)) for (i, r) in enumerate(nearest)]
end

function _layout(d::WorkingPointDiagram)
    length(d.tunes) == 1 && return _layout_axis(d)
    cmap = Makie.cgrad(Makie.to_color.(Konda._DISTANCE_COLORS))
    crange = (0.0, max(maximum(d.windows[1].distance), eps()))
    nw = length(d.windows)
    panels = Matrix{Panel}(undef, 1, nw)
    colorbar = nothing
    for (i, w) in enumerate(d.windows)
        hm = S.Heatmap(w.nu1, w.nu2, w.distance; colormap=cmap, colorrange=crange)
        colorbar === nothing && (colorbar = S.Colorbar(hm; label=Konda._DISTANCE_LABEL))
        plots = Makie.PlotSpec[hm]
        append!(plots, _resonance_plots(w.lines, d.max_order))
        if i == 1 && nw > 1                          # outline of the zoom
            (x0, x1), (y0, y1) = d.windows[2].xlims, d.windows[2].ylims
            push!(plots, S.Lines([x0, x1, x1, x0, x0], [y0, y0, y1, y1, y0]; color=_ink(),
                                 linewidth=1))
        end
        i == nw && append!(plots, _nearest_plots(d.tunes, [(r.point[1], r.point[2])
                                                           for r in d.nearest]))
        push!(plots, _working_point_plot(d.tunes[1], d.tunes[2]))
        ax = Dict{Symbol,Any}(:xlabel => "ν₁", :ylabel => "ν₂", :limits => (w.xlims, w.ylims),
                              :aspect => DataAspect(), :title => Konda._window_title(d, i))
        panels[1, i] = Panel(ax, plots)
    end
    orders = sort!(unique(l.order for w in d.windows for l in w.lines))
    legend = [_working_point_entry(); _nearest_legend(d.nearest);
              _order_legend(orders, d.max_order)]
    # below the panels in rows of up to four: working point, nearest resonances, orders
    return FigureLayout(panels, legend, :bottom, colorbar, false, cld(length(legend), 4))
end

# one degree of freedom: the distance profile along the tune axis
function _layout_axis(d::WorkingPointDiagram)
    w = d.windows[1]
    colors = Makie.to_color.(Konda._DISTANCE_COLORS)
    dist = vec(w.distance)
    plots = Makie.PlotSpec[S.Band(w.nu1, zero(dist), dist; color=colors[3]),
                           S.Lines(w.nu1, dist; color=colors[5], linewidth=1.5)]
    append!(plots, _resonance_plots(w.lines, d.max_order))
    # dashed lines along the axis, numbers at the top of the resonance lines (the
    # nearest resonance can be too close to the working point to mark beside it)
    ν, h, top = d.tunes[1], Konda._working_point_distance(d), Konda._marker_height(w)
    append!(plots, _nearest_plots((ν, h), [(r.point[1], h) for r in d.nearest],
                                  [(r.point[1], top) for r in d.nearest]))
    push!(plots, _working_point_plot(ν, h))
    legend = [_working_point_entry(); _nearest_legend(d.nearest);
              _order_legend(sort!(unique(l.order for l in w.lines)), d.max_order)]
    # a little room beyond the window for the markers of resonances on its edges
    pad = 0.02 * (w.xlims[2] - w.xlims[1])
    ax = Dict{Symbol,Any}(:xlabel => "ν₁", :ylabel => Konda._DISTANCE_LABEL,
                          :limits => ((w.xlims[1] - pad, w.xlims[2] + pad), w.ylims))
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

# The diffusion over the starting grid (when the points form one) and the tunes
# coloured by it, with the resonance lines; one colour bar for both panels.
function _layout(fm::FrequencyMap)
    crange = Konda._diffusion_range(fm)
    panels = Panel[]
    colorbar = nothing
    if fm.grid !== nothing
        (c1, c2), (xs, ys) = fm.grid
        hm = S.Heatmap(xs, ys, fm.diffusion; colormap=:viridis, colorrange=crange)
        colorbar = S.Colorbar(hm; label=Konda._DIFFUSION_LABEL)
        push!(panels, Panel(Dict{Symbol,Any}(:xlabel => "initial " * _coordinate_name(c1),
                                             :ylabel => "initial " * _coordinate_name(c2)), [hm]))
    end
    N = size(fm.tunes, ndims(fm.tunes))
    T = reshape(fm.tunes, :, N)
    d = vec(fm.diffusion)
    kept = isfinite.(d)
    if N >= 2
        plots = _resonance_plots(fm.lines, fm.max_order)
        x, y, xlabel, ylabel = T[kept, 1], T[kept, 2], "ν₁", "ν₂"
    else
        c = Konda._tune_coordinate(fm.points)
        plots = Makie.PlotSpec[]
        x, y = [p[c] for p in vec(fm.points)][kept], T[kept, 1]
        xlabel, ylabel = "initial " * _coordinate_name(c), "ν₁"
    end
    sc = S.Scatter(x, y; color=d[kept], colormap=:viridis, colorrange=crange, markersize=5,
                   strokewidth=0)
    push!(plots, sc)
    colorbar === nothing && (colorbar = S.Colorbar(sc; label=Konda._DIFFUSION_LABEL))
    push!(panels, Panel(Dict{Symbol,Any}(:xlabel => xlabel, :ylabel => ylabel,
                                         :limits => (fm.xlims, fm.ylims)), plots))
    legend = _order_legend(sort!(unique(l.order for l in fm.lines)), fm.max_order)
    return FigureLayout(reshape(panels, 1, :), legend, :bottom, colorbar, false)
end

# Each orbit in its own 3-D axis, side by side, coloured by the fourth
# coordinate on one scale, with one colour bar for all.
function _layout(v::OrbitView)
    cmap = Makie.cgrad(Makie.to_color.(Konda._COORDINATE_COLORS))
    a, b, c = v.coordinates
    panels = Matrix{Panel}(undef, 1, length(v.orbits))
    sc = nothing
    for (i, o) in enumerate(v.orbits)
        sc = S.Scatter(o[:, a], o[:, b], o[:, c]; color=o[:, v.color], colormap=cmap,
                       colorrange=v.colorrange, markersize=3, strokewidth=0)
        ax = Dict{Symbol,Any}(:xlabel => _coordinate_name(a), :ylabel => _coordinate_name(b),
                              :zlabel => _coordinate_name(c), :title => Konda._orbit_title(v, i),
                              :aspect => (1, 1, 1), :protrusions => (60, 20, 30, 40))  # room for the labels
        panels[1, i] = Panel(ax, Makie.PlotSpec[sc], true)
    end
    colorbar = S.Colorbar(sc; label=_coordinate_name(v.color))
    return FigureLayout(panels, Tuple{Any,String}[], :bottom, colorbar, false)
end

function _layout(s::PoincareSection)
    cs = Konda._section_coordinates(s)
    names = _coordinate_name.(cs)
    pts = reduce(vcat, s.points)
    plots = Makie.PlotSpec[S.Scatter((pts[:, k] for k in cs)...; color=_color(:tracking),
                                     markersize=3, strokewidth=0)]
    ax = Dict{Symbol,Any}(:xlabel => names[1], :ylabel => names[2],
                          :title => "section " * Konda._section_label(s))
    if s.dims == 3
        ax[:zlabel] = names[3]
        ax[:aspect] = (1, 1, 1)
        ax[:protrusions] = (60, 20, 30, 40)
    end
    return FigureLayout(reshape([Panel(ax, plots, s.dims == 3)], 1, 1),
                        Tuple{Any,String}[], :bottom, nothing, false)
end

# ---------------------------------------------------------------------------
# Assembly

function _gridspec(L::FigureLayout)
    nr, nc = size(L.panels)
    axes = [(p.axis3 ? S.Axis3 : S.Axis)(; plots=p.plots, pairs(p.axis)...) for p in L.panels]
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
        elseif L.legend_columns > 1
            push!(content, (nr + 1, 1:ncol) => S.Legend(elements, labels; nbanks=L.legend_columns,
                                                        framevisible=false, tellwidth=false,
                                                        tellheight=true))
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
    plot!(ax::Makie.Axis3, v::OrbitView; panel=1)
    plot!(ax::Makie.Axis3, s::PoincareSection)

Draw one panel of a Konda result into an existing axis: the only panel of a
`PhasePortrait`, `TuneDiagram`, `ActionAngle` or `PoincareSection`; for an
`OrbitView`, orbit number `panel`, into an `Axis3`; for a `WorkingPointDiagram`,
`panel = 1` for the whole window and `panel = 2` for the zoom on the working
point; for a `FrequencyMap`, `panel = 1` for the diffusion over the starting
grid and `panel = 2` for the tunes (the only panel when the points are no
grid); for an `AmplitudeScan`, `panel = (row, column)` or a linear index into
its grid of panels (row 1 the tunes, row 2 the invariant fluctuation, one
column per degree of freedom).
Axis labels are set when the axis has none, and the log scale of the
fluctuation panel when the axis is still linear.
"""
function Makie.plot!(ax::Makie.Axis, x::KondaPlot2D; panel=1)
    p = _layout(x).panels[panel...]
    p.axis3 && throw(ArgumentError("a 3-D section needs an Axis3"))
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

function Makie.plot!(ax::Makie.Axis3, v::Union{OrbitView,PoincareSection}; panel=1)
    p = _layout(v).panels[panel]
    p.axis3 || throw(ArgumentError("use poincare_section(s; dims=3) for an Axis3"))
    # Axis3 labels its axes "x", "y", "z" until told otherwise
    for (k, default) in ((:xlabel, "x"), (:ylabel, "y"), (:zlabel, "z"))
        Makie.to_value(getproperty(ax, k)) == default && setproperty!(ax, k, p.axis[k])
    end
    return plot!(ax, p.plots)
end

Makie.plot!(::Makie.Axis, ::OrbitView; panel=1) =
    throw(ArgumentError("an OrbitView is drawn in three dimensions: pass an Axis3"))

end # module
