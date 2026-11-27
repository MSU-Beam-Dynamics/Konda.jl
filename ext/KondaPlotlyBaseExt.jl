module KondaPlotlyBaseExt

# PlotlyBase rendering of Konda's plot-ready results (src/plotdata.jl).
#
#   Plot(x; layout...)   a PlotlyBase.Plot with labelled axes and a legend
#
# PlotlyJS builds on PlotlyBase, so `PlotlyJS.plot(x)` works as well. Keyword
# arguments are set on the layout, e.g. `Plot(scan; title = "Hénon map")`.
# The figures mirror the Makie extension: same panels, colours and labels.

using Konda
using Konda: AmplitudeScan, PhasePortrait, TuneDiagram, ActionAngle,
             _method_color, _method_label, _order_style, _subscript, _amplitude_label,
             _draw_order, _series_markersize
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

"""
    Plot(diagram::TuneDiagram; layout...)

Resonance lines (darker and thicker for lower orders; hover shows `n` and `k`),
tune footprints and the working point, with equal scales on both axes.
"""
function PlotlyBase.Plot(td::TuneDiagram; kwargs...)
    traces = GenericTrace[]
    orders = sort!(unique(l.order for l in td.lines))
    for ord in orders
        xs, ys, txt = Union{Float64,Nothing}[], Union{Float64,Nothing}[], String[]
        for l in td.lines
            l.order == ord || continue
            label = "n = ($(l.n[1]), $(l.n[2])), k = $(l.k)"
            append!(xs, (l.x[1], l.x[2], nothing))
            append!(ys, (l.y[1], l.y[2], nothing))
            append!(txt, (label, label, ""))
        end
        st = _order_style(ord, td.max_order)
        push!(traces, scatter(x=xs, y=ys, text=txt, mode="lines", name="order $ord",
                              line=attr(color=st.color, width=st.linewidth),
                              hoverinfo="text"))
    end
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
    push!(traces, scatter(x=[td.tunes[1]], y=[td.tunes[2]], mode="markers", name="working point",
                          marker=attr(color=_method_color(:tracking), size=14, symbol="x",
                                      line=attr(color="white", width=1.5)),
                          hovertemplate="ν₁ = %{x:.6f}<br>ν₂ = %{y:.6f}<extra>working point</extra>"))
    layout = Layout(xaxis=attr(title=attr(text="ν₁"), range=collect(td.xlims), constrain="domain"),
                    yaxis=attr(title=attr(text="ν₂"), range=collect(td.ylims),
                               scaleanchor="x", scaleratio=1, constrain="domain"),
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

end # module
