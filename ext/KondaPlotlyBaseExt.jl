module KondaPlotlyBaseExt

# PlotlyBase rendering of Konda's plot-ready results (src/plotdata.jl).
#
#   Plot(x; layout...)   a PlotlyBase.Plot with labelled axes and a legend
#
# PlotlyJS builds on PlotlyBase, so `PlotlyJS.plot(x)` works as well. Keyword
# arguments are set on the layout, e.g. `Plot(scan; title = "Hénon map")`.
# The figures mirror the Makie extension: same panels, colours and labels.

using Konda
using Konda: AmplitudeScan, PhasePortrait, TuneDiagram, WorkingPointDiagram, ActionAngle,
             FrequencyMap, OrbitView, PoincareSection, _coordinate_name, _method_color, _method_label, _order_style, _subscript, _amplitude_label,
             _draw_order, _series_markersize, _resonance_label, _near_label
using PlotlyBase
using PlotlyBase: Plot, Layout, GenericTrace, attr

# JSON has no NaN: missing values become null, which Plotly draws as gaps
_js(v) = [isfinite(x) ? Float64(x) : nothing for x in v]
_jspos(v) = [isfinite(x) && x > 0 ? Float64(x) : nothing for x in v]   # for log axes
# Plotly's z[i][j] sits at (x[j], y[i]) with `transpose = false` (PlotlyBase sets it
# true by default for heatmaps and contours); Konda stores values[i, k] at (x[i], p[k])
# (6 significant digits are plenty for a grid and halve the size of the page)
_zrows(M::AbstractMatrix) = [_js(round.(M[:, k]; sigdigits=6)) for k in axes(M, 2)]

_dash(m::Symbol) = m === :normal_form ? "dash" : "solid"
_line(m::Symbol; width=2) = attr(color=_method_color(m), width=width, dash=_dash(m))
_markers(color; size=8, symbol="circle") = attr(color=color, size=size, symbol=symbol)

# whole decades on a log axis, at most about six of them
function _decade_step(vs...)
    v = [log10(x) for w in vs for x in w if isfinite(x) && x > 0]
    isempty(v) && return 1
    return max(1, cld(ceil(Int, maximum(v)) - floor(Int, minimum(v)), 5))
end

# axis k of a manual subplot grid: "x", "x2", …; layout keys :xaxis, :xaxis2, …
_axname(k) = k == 1 ? "" : string(k)

function _finish(traces, layout; kwargs...)
    for (k, v) in kwargs
        layout[k] = v
    end
    return Plot(traces, layout)
end

const _PI_TICKS = (tickvals=[-π, -π / 2, 0, π / 2, π], ticktext=["−π", "−π/2", "0", "π/2", "π"])

# The cyclic "twilight" colour map of the Makie figures, for the angle: plotly.js
# has no cyclic scale built in (the named ones of plotly.py do not exist there).
const _TWILIGHT = [[0.0, "#e2d9e2"], [0.0625, "#c2ced4"], [0.125, "#93b4c6"], [0.1875, "#7297c1"],
                   [0.25, "#6276ba"], [0.3125, "#5e51ad"], [0.375, "#592a8f"], [0.4375, "#45135c"],
                   [0.5, "#2f1436"], [0.5625, "#4a1342"], [0.625, "#741e4f"], [0.6875, "#983550"],
                   [0.75, "#b25652"], [0.8125, "#c27c63"], [0.875, "#cca287"], [0.9375, "#d8c6bd"],
                   [1.0, "#e2d9e2"]]

# Plotly contours are evenly spaced. A monotone piecewise-linear map sending the
# sorted levels to 1, 2, …, L lets one trace draw arbitrary levels, instead of
# one trace (and one copy of the grid) per level.
function _level_index(values::AbstractMatrix, levels::AbstractVector)
    L = length(levels)
    L == 1 && return values .- levels[1] .+ 1
    return map(values) do v
        k = clamp(searchsortedlast(levels, v), 1, L - 1)
        k + (v - levels[k]) / (levels[k+1] - levels[k])
    end
end

# ---------------------------------------------------------------------------

"""
    Plot(scan::AmplitudeScan; layout...)

Tune of every degree of freedom against the starting amplitude (top row) above
the invariant fluctuation along the tracked orbits (bottom row, log scale),
one column per degree of freedom.
"""
function PlotlyBase.Plot(s::AmplitudeScan; kwargs...)
    nd = length(s.linear_tunes)
    a = s.amplitude
    xname = _amplitude_label(s)
    has_nf = any(isfinite, s.normal_form)
    has_tr = any(isfinite, s.tracking)
    gap = 0.08
    w = (1 - gap * (nd - 1)) / nd
    rows = ([0.56, 1.0], [0.0, 0.44])
    traces = GenericTrace[]
    layout = Layout(hovermode="closest",
                    legend=attr(orientation="h", x=0.5, xanchor="center", y=-0.14, yanchor="top"))
    finite_a = filter(isfinite, a)
    amin, amax = isempty(finite_a) ? (0.0, 1.0) : extrema(finite_a)
    annotations = Any[]
    for j in 1:nd, r in 1:2
        k = (r - 1) * nd + j
        xa, ya = "x" * _axname(k), "y" * _axname(k)
        dom = [(j - 1) * (w + gap), (j - 1) * (w + gap) + w]
        xattr = Dict{Symbol,Any}(:domain => dom, :anchor => ya, :showticklabels => r == 2)
        k > 1 && (xattr[:matches] = "x")                    # one zoom for every panel
        r == 2 && (xattr[:title] = attr(text=xname))
        layout[Symbol("xaxis", _axname(k))] = attr(; xattr...)
        yattr = Dict{Symbol,Any}(:domain => rows[r], :anchor => xa,
            :title => attr(text=r == 1 ? "ν" * _subscript(j) : "invariant fluctuation"))
        r == 1 && (yattr[:type] = "linear")
        r == 2 && merge!(yattr, Dict(:type => "log", :exponentformat => "power",
                                     :dtick => _decade_step(s.fluctuation_linear[:, j],
                                                            s.fluctuation_koopman[:, j],
                                                            s.fluctuation_normal_form[:, j])))
        layout[Symbol("yaxis", _axname(k))] = attr(; yattr...)
        show = j == 1
        ν = "ν" * _subscript(j)
        if r == 1
            push!(traces, scatter(x=[amin, amax], y=fill(s.linear_tunes[j], 2), mode="lines",
                                  name="linear", legendgroup="linear", showlegend=show,
                                  line=_line(:linear; width=1), xaxis=xa, yaxis=ya,
                                  hovertemplate="linear $ν = %{y:.8f}<extra></extra>"))
            push!(traces, scatter(x=_js(a), y=_js(s.koopman[:, j]), mode="lines",
                                  name="Koopman", legendgroup="koopman", showlegend=show,
                                  line=_line(:koopman), xaxis=xa, yaxis=ya,
                                  hovertemplate="Koopman $ν = %{y:.8f}<extra></extra>"))
            has_nf && push!(traces, scatter(x=_js(a), y=_js(s.normal_form[:, j]), mode="lines",
                                            name="normal form", legendgroup="normal_form",
                                            showlegend=show, line=_line(:normal_form),
                                            xaxis=xa, yaxis=ya,
                                            hovertemplate="normal form $ν = %{y:.8f}<extra></extra>"))
            has_tr && push!(traces, scatter(x=_js(a), y=_js(s.tracking[:, j]), mode="markers",
                                            name=_method_label(:tracking), legendgroup="tracking",
                                            showlegend=show,
                                            marker=_markers(_method_color(:tracking)),
                                            xaxis=xa, yaxis=ya,
                                            hovertemplate="tracking $ν = %{y:.8f}<extra></extra>"))
        else
            series = [(:linear, s.fluctuation_linear), (:koopman, s.fluctuation_koopman)]
            has_nf && push!(series, (:normal_form, s.fluctuation_normal_form))
            for (m, F) in series
                push!(traces, scatter(x=_js(a), y=_jspos(F[:, j]), mode="lines",
                                      name=_method_label(m), legendgroup=string(m),
                                      showlegend=false, line=_line(m), xaxis=xa, yaxis=ya,
                                      hovertemplate="$(_method_label(m)): %{y:.2e}<extra></extra>"))
            end
        end
        if r == 1 && nd > 1
            push!(annotations, attr(text="degree of freedom $j", xref="paper", yref="paper",
                                    x=dom[1] + w / 2, y=1.0, xanchor="center", yanchor="bottom",
                                    showarrow=false))
        end
    end
    isempty(annotations) || (layout[:annotations] = annotations)
    return _finish(traces, layout; kwargs...)
end

"""
    Plot(portrait::PhasePortrait; layout...)

Tracked orbits as points and the invariant as contour lines in the phase plane,
over the eigenfunction angle when the portrait carries it.
"""
function PlotlyBase.Plot(pp::PhasePortrait; kwargs...)
    j = _subscript(pp.plane)
    traces = GenericTrace[]
    if !isempty(pp.angle)
        push!(traces, heatmap(x=pp.x, y=pp.p, z=_zrows(pp.angle), transpose=false,
                              colorscale=_TWILIGHT, zmin=-π, zmax=π, name="angle",
                              colorbar=attr(title=attr(text="angle"), tickvals=[-π, 0, π],
                                            ticktext=["−π", "0", "π"]),
                              hovertemplate="x$j = %{x:.4g}<br>p$j = %{y:.4g}<br>angle = %{z:.3f}<extra></extra>"))
    end
    if !isempty(pp.orbits)
        pts = reduce(vcat, pp.orbits)
        # WebGL only when SVG would be slow: it is missing in some browsers and exports
        kind = size(pts, 1) > 20_000 ? "scattergl" : "scatter"
        push!(traces, GenericTrace(kind; x=pts[:, 1], y=pts[:, 2], mode="markers",
                                   name="tracking", marker=_markers(_method_color(:tracking); size=3),
                                   hovertemplate="x$j = %{x:.4g}<br>p$j = %{y:.4g}<extra>tracking</extra>"))
    end
    if !isempty(pp.levels)
        z = _zrows(_level_index(pp.values, pp.levels))
        L = length(pp.levels)
        blue = _method_color(:koopman)
        line(color, width) = contour(x=pp.x, y=pp.p, z=z, transpose=false, autocontour=false,
                                     contours_start=1, contours_end=L, contours_size=1,
                                     contours_coloring="lines", showscale=false,
                                     colorscale=[[0, color], [1, color]], line_width=width,
                                     legendgroup="invariant", showlegend=false, hoverinfo="skip")
        # over the angle, a white halo keeps the contours legible on any colour
        isempty(pp.angle) || push!(traces, line("white", 4))
        push!(traces, line(blue, 1.5))
        # legend entry for the contours
        push!(traces, scatter(x=[nothing], y=[nothing], mode="lines", name=pp.label,
                              legendgroup="invariant", line=attr(color=blue, width=1.5)))
    end
    layout = Layout(xaxis=attr(title=attr(text="x$j"), range=collect(extrema(pp.x))),
                    yaxis=attr(title=attr(text="p$j"), range=collect(extrema(pp.p))),
                    hovermode="closest",
                    legend=attr(orientation="h", x=0.5, xanchor="center", y=-0.15, yanchor="top"))
    return _finish(traces, layout; kwargs...)
end

# Legend order, as in the Makie figures: the working point, then the footprints
# or nearest resonances (default rank 1000, in trace order), then the orders.

# Resonance lines, one trace per order, with the resonance on hover. An order
# gets a legend entry the first time it appears (`seen` carries that across
# panels), and its legend group toggles it in every panel.
function _resonance_traces(lines, max_order; xaxis="x", yaxis="y", seen=Set{Int}())
    traces = GenericTrace[]
    for ord in sort!(unique(l.order for l in lines))
        xs, ys, txt = Union{Float64,Nothing}[], Union{Float64,Nothing}[], String[]
        for l in lines
            l.order == ord || continue
            label = _resonance_label(l.n, l.k)
            append!(xs, (l.x[1], l.x[2], nothing))
            append!(ys, (l.y[1], l.y[2], nothing))
            append!(txt, (label, label, ""))
        end
        st = _order_style(ord, max_order)
        push!(traces, scatter(x=xs, y=ys, text=txt, mode="lines", name="order $ord",
                              legendgroup="order $ord", showlegend=!(ord in seen),
                              legendrank=1000 + ord,
                              line=attr(color=st.color, width=st.linewidth),
                              hoverinfo="text", xaxis=xaxis, yaxis=yaxis))
        push!(seen, ord)
    end
    return traces
end

_working_point_trace(x, y; xaxis="x", yaxis="y", showlegend=true, hover="") =
    scatter(x=[x], y=[y], mode="markers", name="working point", legendgroup="working point",
            showlegend=showlegend, legendrank=1, xaxis=xaxis, yaxis=yaxis,
            marker=attr(color=_method_color(:tracking), size=14, symbol="x",
                        line=attr(color="white", width=1.5)),
            hovertemplate=hover * "<extra>working point</extra>")

"""
    Plot(diagram::TuneDiagram; layout...)

Resonance lines (darker and thicker for lower orders; hover names the
resonance), tune footprints and the working point, with equal scales on both
axes.
"""
function PlotlyBase.Plot(td::TuneDiagram; kwargs...)
    traces = _resonance_traces(td.lines, td.max_order)
    seen = Set{Symbol}()
    for fp in _draw_order(td.footprints)
        m = fp.method
        c = m === :footprint ? _method_color(:koopman) : _method_color(m)
        name = m === :footprint ? "footprint" : _method_label(m)
        tr = m === :tracking ?
             scatter(x=_js(fp.tunes[:, 1]), y=_js(fp.tunes[:, 2]), mode="markers",
                     marker=_markers(c; size=5)) :
             scatter(x=_js(fp.tunes[:, 1]), y=_js(fp.tunes[:, 2]), mode="lines+markers",
                     line=attr(color=c, width=1.5, dash=_dash(m)), marker=_markers(c; size=6))
        tr[:name] = name
        tr[:legendgroup] = string(m)
        tr[:showlegend] = !(m in seen)
        tr[:hovertemplate] = "ν₁ = %{x:.6f}<br>ν₂ = %{y:.6f}<extra>$name</extra>"
        push!(traces, tr)
        push!(seen, m)
    end
    push!(traces, _working_point_trace(td.tunes[1], td.tunes[2];
                                       hover="ν₁ = %{x:.6f}<br>ν₂ = %{y:.6f}"))
    layout = Layout(xaxis=attr(title=attr(text="ν₁"), range=collect(td.xlims), constrain="domain"),
                    yaxis=attr(title=attr(text="ν₂"), range=collect(td.ylims),
                               scaleanchor="x", scaleratio=1, constrain="domain"),
                    hovermode="closest")
    return _finish(traces, layout; kwargs...)
end

# the distance shading of the Makie figures as a Plotly colour scale
const _DISTANCE_SCALE = [[(i - 1) / (length(Konda._DISTANCE_COLORS) - 1), c]
                         for (i, c) in enumerate(Konda._DISTANCE_COLORS)]

# Dashed lines from the working point to the nearest resonances, and a white
# disc with the number of each resonance at `marks` (by default the ends of the
# lines); one legend entry per resonance.
function _nearest_traces(wp, ends, nearest; marks=ends, xaxis="x", yaxis="y")
    isempty(ends) && return GenericTrace[]
    ink = _method_color(:tracking)
    xs, ys = Union{Float64,Nothing}[], Union{Float64,Nothing}[]
    for q in ends
        append!(xs, (wp[1], q[1], nothing))
        append!(ys, (wp[2], q[2], nothing))
    end
    traces = GenericTrace[scatter(x=xs, y=ys, mode="lines", showlegend=false, hoverinfo="skip",
                                  line=attr(color=ink, width=1.25, dash="dash"),
                                  xaxis=xaxis, yaxis=yaxis)]
    for (i, (q, r)) in enumerate(zip(marks, nearest))
        name = "$i: " * _near_label(r)
        push!(traces, scatter(x=[q[1]], y=[q[2]], mode="markers+text", text=[string(i)],
                              textposition="middle center", textfont=attr(size=10, color=ink),
                              marker=attr(color="white", size=17, line=attr(color=ink, width=1)),
                              name=name, xaxis=xaxis, yaxis=yaxis,
                              hovertemplate="<extra>" * name * "</extra>"))
    end
    return traces
end

"""
    Plot(diagram::WorkingPointDiagram; layout...)

The distance from the nearest resonance as shading, the resonance lines and the
working point; with two degrees of freedom the whole window beside a zoom on
the working point, with one the distance profile along the tune axis. Dashed
lines join the working point to the nearest resonances, numbered as in the
legend. Hover shows the distance anywhere and names each resonance line.
"""
function PlotlyBase.Plot(d::WorkingPointDiagram; kwargs...)
    length(d.tunes) == 1 && return _plot_axis(d; kwargs...)
    nw = length(d.windows)
    gap = 0.1
    w = (1 - gap * (nw - 1)) / nw
    zmax = max(maximum(d.windows[1].distance), eps())
    traces = GenericTrace[]
    layout = Layout(hovermode="closest",
                    legend=attr(orientation="h", x=0.5, xanchor="center", y=-0.15, yanchor="top"))
    annotations, shapes = Any[], Any[]
    seen = Set{Int}()
    for (i, win) in enumerate(d.windows)
        xa, ya = "x" * _axname(i), "y" * _axname(i)
        dom = [(i - 1) * (w + gap), (i - 1) * (w + gap) + w]
        layout[Symbol("xaxis", _axname(i))] = attr(domain=dom, anchor=ya, range=collect(win.xlims),
                                                  title=attr(text="ν₁"), constrain="domain")
        layout[Symbol("yaxis", _axname(i))] = attr(anchor=xa, range=collect(win.ylims),
                                                  title=attr(text="ν₂"), scaleanchor=xa,
                                                  scaleratio=1, constrain="domain")
        push!(traces, heatmap(x=win.nu1, y=win.nu2, z=_zrows(win.distance), transpose=false,
                              colorscale=_DISTANCE_SCALE, zmin=0, zmax=zmax, showscale=i == nw,
                              colorbar=attr(title=attr(text=Konda._DISTANCE_LABEL, side="right")),
                              name="Δ", xaxis=xa, yaxis=ya,
                              hovertemplate="ν₁ = %{x:.4f}<br>ν₂ = %{y:.4f}<br>Δ = %{z:.4f}<extra></extra>"))
        append!(traces, _resonance_traces(win.lines, d.max_order; xaxis=xa, yaxis=ya, seen=seen))
        if i == 1 && nw > 1                          # outline of the zoom
            z = d.windows[2]
            push!(shapes, attr(type="rect", xref=xa, yref=ya, x0=z.xlims[1], x1=z.xlims[2],
                               y0=z.ylims[1], y1=z.ylims[2],
                               line=attr(color=_method_color(:tracking), width=1)))
        end
        i == nw && append!(traces, _nearest_traces(d.tunes, [(r.point[1], r.point[2])
                                                             for r in d.nearest],
                                                   d.nearest; xaxis=xa, yaxis=ya))
        push!(traces, _working_point_trace(d.tunes[1], d.tunes[2]; xaxis=xa, yaxis=ya,
                                           showlegend=i == 1,
                                           hover="ν₁ = %{x:.6f}<br>ν₂ = %{y:.6f}"))
        title = Konda._window_title(d, i)
        isempty(title) || push!(annotations, attr(text=title, xref="paper", yref="paper",
                                                  x=dom[1] + w / 2, y=1.0, xanchor="center",
                                                  yanchor="bottom", showarrow=false))
    end
    isempty(annotations) || (layout[:annotations] = annotations)
    isempty(shapes) || (layout[:shapes] = shapes)
    return _finish(traces, layout; kwargs...)
end

"""
    Plot(fm::FrequencyMap; layout...)

The diffusion `log₁₀ |Δν|` over the starting grid (when the points form one)
beside the tunes coloured by it, with the resonance lines; one colour bar for
both. Hover gives the starting point or the tunes and the diffusion.
"""
function PlotlyBase.Plot(fm::FrequencyMap; kwargs...)
    cmin, cmax = Konda._diffusion_range(fm)
    traces = GenericTrace[]
    layout = Layout(hovermode="closest",
                    legend=attr(orientation="h", x=0.5, xanchor="center", y=-0.15, yanchor="top"))
    np = fm.grid === nothing ? 1 : 2
    gap = 0.12
    w = (1 - gap * (np - 1)) / np
    cbar = attr(title=attr(text=Konda._DIFFUSION_LABEL, side="right"))
    if fm.grid !== nothing
        (c1, c2), (xs, ys) = fm.grid
        n1, n2 = _coordinate_name(c1), _coordinate_name(c2)
        layout[:xaxis] = attr(domain=[0, w], anchor="y", title=attr(text="initial " * n1))
        layout[:yaxis] = attr(anchor="x", title=attr(text="initial " * n2))
        push!(traces, heatmap(x=xs, y=ys, z=_zrows(fm.diffusion), transpose=false,
                              colorscale="Viridis", zmin=cmin, zmax=cmax, showscale=true,
                              colorbar=cbar, name="diffusion",
                              hovertemplate="$n1 = %{x}<br>$n2 = %{y}<br>log₁₀ |Δν| = %{z:.2f}<extra></extra>"))
    end
    xa, ya = "x" * _axname(np), "y" * _axname(np)
    N = size(fm.tunes, ndims(fm.tunes))
    T = reshape(fm.tunes, :, N)
    d = vec(fm.diffusion)
    kept = isfinite.(d)
    if N >= 2
        append!(traces, _resonance_traces(fm.lines, fm.max_order; xaxis=xa, yaxis=ya))
        x, y, xl, yl = T[kept, 1], T[kept, 2], "ν₁", "ν₂"
    else
        c = Konda._tune_coordinate(fm.points)
        x, y = [p[c] for p in vec(fm.points)][kept], T[kept, 1]
        xl, yl = "initial " * _coordinate_name(c), "ν₁"
    end
    push!(traces, scatter(x=x, y=y, mode="markers", name="tunes", showlegend=false,
                          xaxis=xa, yaxis=ya,
                          marker=attr(size=5, color=d[kept], colorscale="Viridis", cmin=cmin,
                                      cmax=cmax, showscale=np == 1, colorbar=cbar),
                          customdata=d[kept],
                          hovertemplate="$xl = %{x:.6f}<br>$yl = %{y:.6f}<br>log₁₀ |Δν| = %{customdata:.2f}<extra></extra>"))
    layout[Symbol("xaxis", _axname(np))] = attr(domain=[(np - 1) * (w + gap), 1], anchor=ya,
                                               range=collect(fm.xlims), title=attr(text=xl))
    layout[Symbol("yaxis", _axname(np))] = attr(anchor=xa, range=collect(fm.ylims),
                                               title=attr(text=yl))
    return _finish(traces, layout; kwargs...)
end

# one degree of freedom: the distance profile along the tune axis
function _plot_axis(d::WorkingPointDiagram; kwargs...)
    win = d.windows[1]
    colors = Konda._DISTANCE_COLORS
    traces = GenericTrace[scatter(x=win.nu1, y=vec(win.distance), mode="lines", fill="tozeroy",
                                  fillcolor=colors[3], line=attr(color=colors[5], width=1.5),
                                  name="Δ", showlegend=false,
                                  hovertemplate="ν₁ = %{x:.4f}<br>Δ = %{y:.4f}<extra></extra>")]
    append!(traces, _resonance_traces(win.lines, d.max_order))
    # dashed lines along the axis, numbers at the top of the resonance lines
    ν, h, top = d.tunes[1], Konda._working_point_distance(d), Konda._marker_height(win)
    append!(traces, _nearest_traces((ν, h), [(r.point[1], h) for r in d.nearest], d.nearest;
                                    marks=[(r.point[1], top) for r in d.nearest]))
    push!(traces, _working_point_trace(ν, h; hover="ν₁ = %{x:.6f}<br>Δ = %{y:.4f}"))
    pad = 0.02 * (win.xlims[2] - win.xlims[1])
    layout = Layout(xaxis=attr(title=attr(text="ν₁"), range=[win.xlims[1] - pad, win.xlims[2] + pad]),
                    yaxis=attr(title=attr(text=Konda._DISTANCE_LABEL), range=collect(win.ylims)),
                    hovermode="closest")
    return _finish(traces, layout; kwargs...)
end

"""
    Plot(aa::ActionAngle; layout...)

Relative deviation of each action from its mean against its angle along the
orbit: flat for an exact invariant.
"""
function PlotlyBase.Plot(aa::ActionAngle; kwargs...)
    j = _subscript(aa.plane)
    traces = GenericTrace[]
    for s in _draw_order(aa.series)
        name = _method_label(s.method)
        push!(traces, scatter(x=_js(s.angle), y=_js(s.deviation), mode="markers", name=name,
                              marker=_markers(_method_color(s.method); size=_series_markersize(s.method)),
                              hovertemplate="θ$j = %{x:.3f}<br>J$j/⟨J$j⟩ − 1 = %{y:.3e}<extra>$name</extra>"))
    end
    layout = Layout(xaxis=attr(title=attr(text="angle θ$j"), range=[-π, π],
                               tickvals=_PI_TICKS.tickvals, ticktext=_PI_TICKS.ticktext),
                    yaxis=attr(title=attr(text="J$j / ⟨J$j⟩ − 1"), exponentformat="power"),
                    hovermode="closest",
                    legend=attr(orientation="h", x=0.5, xanchor="center", y=-0.15, yanchor="top"))
    return _finish(traces, layout; kwargs...)
end

# the shading of a coordinate in the Makie figures as a Plotly colour scale
const _COORDINATE_SCALE = [[(i - 1) / (length(Konda._COORDINATE_COLORS) - 1), c]
                           for (i, c) in enumerate(Konda._COORDINATE_COLORS)]

"""
    Plot(v::OrbitView; layout...)

Each orbit in its own 3-D scene, side by side, in three phase-space
coordinates and coloured by a fourth on one scale; the starting point, tunes
and diffusion of each orbit above its scene. Drag to rotate; hover gives the
four coordinates and the turn.
"""
function PlotlyBase.Plot(v::OrbitView; kwargs...)
    n = length(v.orbits)
    a, b, c = v.coordinates
    names = _coordinate_name.((a, b, c, v.color))
    gap = 0.04
    w = (1 - gap * (n - 1)) / n
    traces = GenericTrace[]
    layout = Layout(showlegend=false)
    annotations = Any[]
    for (i, o) in enumerate(v.orbits)
        scene = "scene" * _axname(i)
        dom = [(i - 1) * (w + gap), (i - 1) * (w + gap) + w]
        # the camera a little farther and lower than Plotly's default, near the Makie view,
        # so that the axis labels stay inside the scene
        layout[Symbol(scene)] = attr(domain=attr(x=dom, y=[0, 0.86]), aspectmode="cube",
                                     camera=attr(eye=attr(x=1.6, y=1.6, z=0.95)),
                                     xaxis=attr(title=attr(text=names[1])),
                                     yaxis=attr(title=attr(text=names[2])),
                                     zaxis=attr(title=attr(text=names[3])))
        push!(traces, scatter3d(x=o[:, a], y=o[:, b], z=o[:, c], mode="markers", scene=scene,
                                name="orbit $i", customdata=[[x, t] for (t, x) in
                                                             zip(0:size(o, 1)-1, o[:, v.color])],
                                marker=attr(size=2, color=o[:, v.color],
                                            colorscale=_COORDINATE_SCALE, cmin=v.colorrange[1],
                                            cmax=v.colorrange[2], showscale=i == n,
                                            colorbar=attr(title=attr(text=names[4], side="right"))),
                                hovertemplate="$(names[1]) = %{x:.5g}<br>$(names[2]) = %{y:.5g}<br>" *
                                              "$(names[3]) = %{z:.5g}<br>$(names[4]) = %{customdata[0]:.5g}" *
                                              "<br>turn %{customdata[1]}<extra>orbit $i</extra>"))
        push!(annotations, attr(text=replace(Konda._orbit_title(v, i), "\n" => "<br>"),
                                xref="paper", yref="paper", x=dom[1] + w / 2, y=1.0,
                                xanchor="center", yanchor="top", showarrow=false))
    end
    layout[:annotations] = annotations
    return _finish(traces, layout; kwargs...)
end

"""
    Plot(s::PoincareSection; layout...)

The points of the orbits on the surface of section, in two or three dimensions. Hover gives the orbit and the turn of each point.
"""
function PlotlyBase.Plot(s::PoincareSection; kwargs...)
    cs = Konda._section_coordinates(s)
    names = _coordinate_name.(cs)
    pts = reduce(vcat, s.points)
    custom = [[i, t] for (i, ts) in enumerate(s.turns) for t in ts]
    title = attr(text="section " * Konda._section_label(s))
    axes = [attr(title=attr(text=name)) for name in names]
    hover = join(("$(name) = %{$(axis):.5g}" for (name, axis) in zip(names, ("x","y","z"))), "<br>")
    opts = (; x=pts[:, cs[1]], y=pts[:, cs[2]], mode="markers", name="section",
            customdata=custom, marker=_markers(_method_color(:tracking); size=3),
            hovertemplate=hover * "<br>orbit %{customdata[0]}, turn %{customdata[1]}<extra></extra>")
    if s.dims == 3
        traces = GenericTrace[scatter3d(; opts..., z=pts[:, cs[3]])]
        layout = Layout(title=title, scene=attr(xaxis=axes[1], yaxis=axes[2], zaxis=axes[3],
                                               aspectmode="cube"))
    else
        kind = size(pts, 1) > 20_000 ? "scattergl" : "scatter"
        traces = GenericTrace[GenericTrace(kind; opts...)]
        layout = Layout(xaxis=axes[1], yaxis=axes[2], title=title, hovermode="closest")
    end
    return _finish(traces, layout; kwargs...)
end

end # module
