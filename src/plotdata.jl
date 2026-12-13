# Plot-ready results. Each container below holds plain arrays computed from an
# analysis and knows nothing about a plotting library; the package extensions
# render them with the engine's own `plot`:
#
#   Makie (CairoMakie, GLMakie, WGLMakie)  →  ext/KondaMakieExt.jl
#   PlotlyBase (and PlotlyJS on top of it) →  ext/KondaPlotlyBaseExt.jl
#
# Both engines draw the same figure from the same fields, so the fields are
# also the way to plot with any other engine.

# Presentation shared by both extensions, so that a method has the same name and
# colour in every figure and in either engine. Tracking is the reference and is
# drawn as neutral markers; the linear reference is a muted gray.
const _METHOD_LABEL = Dict(:linear => "linear", :koopman => "Koopman",
                           :normal_form => "normal form", :tracking => "tracking (NAFF)")
const _METHOD_COLOR = Dict(:linear => "#898781", :koopman => "#2a78d6",
                           :normal_form => "#eb6834", :tracking => "#0b0b0b")
_method_label(m::Symbol) = get(_METHOD_LABEL, m, string(m))
_method_color(m::Symbol) = get(_METHOD_COLOR, m, "#6250d6")

# Where series overlap the reference goes behind and Koopman on top; the
# normal form, which often coincides with Koopman, gets larger markers so that
# both stay visible.
const _DRAW_ORDER = Dict(:tracking => 0, :linear => 1, :normal_form => 2, :koopman => 3)
_draw_order(series) = sort(series; by=s -> get(_DRAW_ORDER, s.method, 4))
_series_markersize(m::Symbol) = m === :normal_form ? 6 : 4

# Resonance lines are context, so they stay gray: lower orders darker and thicker.
function _order_style(order::Integer, max_order::Integer)
    t = max_order <= 1 ? 0.0 : (order - 1) / (max_order - 1)
    dark, light = (0x52, 0x51, 0x4e), (0xc3, 0xc2, 0xb7)
    rgb = map((d, l) -> round(Int, (1 - t) * d + t * l), dark, light)
    return (color="#" * join(string(v; base=16, pad=2) for v in rgb), linewidth=2.0 - 1.25t)
end

# coordinate names for axis labels: x₁, p₁, x₂, …
_subscript(j::Integer) = join(Char(0x2080 + d) for d in reverse(digits(j)))
_coordinate_name(k::Integer) = (isodd(k) ? "x" : "p") * _subscript((k + 1) ÷ 2)

_finite_rows(m::AbstractMatrix) = m[[all(isfinite, r) for r in eachrow(m)], :]

# ---------------------------------------------------------------------------
# Tunes and invariant quality against amplitude

"""
    AmplitudeScan

Tunes and invariant quality along a line of starting points, computed by
[`amplitude_scan`](@ref). Row `i` of every matrix belongs to the starting point
`amplitude[i] * direction` and column `j` to degree of freedom `j`. Entries
that were not computed, or whose particle was lost, are `NaN`.

Fields:

- `amplitude`, `direction`, `points` (the starting points, one per row),
  `linear_tunes`, `nturns`, `navg`;
- `koopman`, `normal_form`: tunes from [`tunes`](@ref), averaged over the first
  `navg` turns of the tracked orbit;
- `tracking`: tunes from NAFF on the tracked orbit ([`tune_naff`](@ref) in the
  linear normal coordinates);
- `fluctuation_linear`, `fluctuation_koopman`, `fluctuation_normal_form`:
  [`invariant_fluctuation`](@ref) along the tracked orbit of the linear
  `|zⱼ|`, the Koopman `|wⱼ|` and the normal-form `|ζⱼ|`.

After `using CairoMakie` (or another Makie backend), `using PlotlyJS` or
`using PlotlyBase`, `plot(scan)` draws the tune of every degree of freedom
against the amplitude above its invariant fluctuation.

# Examples

```julia-repl
julia> f = henon_map(0.215);

julia> m = TaylorMap(f, 2, 9);

julia> ka = koopman_analysis(m);

julia> scan = amplitude_scan(ka, [0.1, 0.2, 0.3]; map=f, normal_form=normal_form(m))
AmplitudeScan(3 points along x₁, 1 degree(s) of freedom, amplitude 0.1 … 0.3)

julia> [scan.amplitude scan.koopman scan.tracking]    # Koopman against NAFF
3×3 Matrix{Float64}:
 0.1  0.214669  0.214669
 0.2  0.213631  0.213631
 0.3  0.211756  0.211755

julia> using CairoMakie                               # or PlotlyJS

julia> plot(scan);
```
"""
struct AmplitudeScan
    amplitude::Vector{Float64}         # amplitude of each starting point
    direction::Vector{Float64}         # phase-space direction of the scan (not normalised)
    points::Matrix{Float64}            # starting points amplitude[i] * direction, one per row
    linear_tunes::Vector{Float64}      # linear tune of each degree of freedom
    koopman::Matrix{Float64}           # Koopman tunes, averaged over the first navg turns
    normal_form::Matrix{Float64}       # normal-form tunes, averaged over the first navg turns
    tracking::Matrix{Float64}          # NAFF tunes of the tracked orbit
    fluctuation_linear::Matrix{Float64}       # fluctuation of the linear |zⱼ| along the orbit
    fluctuation_koopman::Matrix{Float64}      # fluctuation of the Koopman |wⱼ| along the orbit
    fluctuation_normal_form::Matrix{Float64}  # fluctuation of the normal-form |ζⱼ| along the orbit
    nturns::Int                        # number of turns tracked
    navg::Int                          # number of turns the Koopman and normal-form tunes average over
end

function Base.show(io::IO, s::AmplitudeScan)
    n = length(s.amplitude)
    print(io, "AmplitudeScan(", n, " points along ", _direction_name(s.direction),
          ", ", length(s.linear_tunes), " degree(s) of freedom")
    n > 0 && print(io, ", amplitude ", minimum(s.amplitude), " … ", maximum(s.amplitude))
    print(io, ")")
end

# "x₁" for a coordinate axis, "(0.707, 0, 0.707, 0)" otherwise
function _direction_name(d::AbstractVector)
    k = findall(!iszero, d)
    length(k) == 1 && d[k[1]] == 1 && return _coordinate_name(k[1])
    g(v) = (r = round(v; sigdigits=3); isinteger(r) ? string(Int(r)) : string(r))
    return "(" * join((g(v) for v in d), ", ") * ")"
end

# axis label of the scan coordinate
_amplitude_label(s::AmplitudeScan) =
    (n = _direction_name(s.direction); startswith(n, "(") ? "amplitude along " * n : "initial " * n)

"""
    amplitude_scan(ka, amplitudes; map=ka.map, plane=1, direction=nothing,
                   normal_form=nothing, nturns=1024, navg=64) -> AmplitudeScan

Track the starting points `a * direction` for every `a` in `amplitudes` with
`map` and compare, at each point, the amplitude-dependent tunes and invariants
of the Koopman analysis `ka` (and of `normal_form`, a [`NormalForm`](@ref) of
the same map, when given) with tracking.

`direction` defaults to the coordinate `x` of degree of freedom `plane`.
`map` is any callable one-turn map: the exact model function or, for a
lattice, [`transverse_map`](@ref). The default, the Taylor map of the analysis
itself, needs no extra input but is only as good as the truncation.
Each point is tracked for `nturns` turns. The Koopman and normal-form tunes are
averaged over the first `navg` turns; NAFF and the invariant fluctuations use
the whole orbit. A point whose orbit leaves the finite numbers is reported as
lost (`NaN`), and the amplitude `0` gets the linear tunes.

A degree of freedom with no amplitude at the starting point has no tune (its
entries are `NaN`): to see the cross-detuning `ν₂(x₁)`, give `direction` a
small component in the second plane, for example `[1, 0, 0.01, 0]`.

Plot the result with `plot(scan)` after loading Makie or PlotlyBase, pass it
to [`tune_diagram`](@ref) as a footprint, or read its fields directly.
"""
function amplitude_scan(ka::KoopmanAnalysis, amplitudes; map=ka.map, plane::Integer=1,
                        direction=nothing, normal_form::Union{Nothing,NormalForm}=nothing,
                        nturns::Integer=1024, navg::Integer=64)
    nv = nvars(ka.map)
    nd = nv ÷ 2
    1 <= plane <= nd || throw(ArgumentError("plane must be between 1 and $nd"))
    dir = direction === nothing ? [k == 2plane - 1 ? 1.0 : 0.0 for k in 1:nv] :
          collect(Float64, direction)
    length(dir) == nv || throw(DimensionMismatch("direction must have $nv coordinates"))
    nturns >= 16 || throw(ArgumentError("nturns must be at least 16 for NAFF"))
    navg >= 1 || throw(ArgumentError("navg must be positive"))
    navg = min(Int(navg), nturns + 1)
    amps = collect(Float64, amplitudes)
    n = length(amps)
    nrm = ka.normalization
    ν0 = collect(nrm.tunes)
    nanmat() = fill(NaN, n, nd)
    P = zeros(n, nv)
    νk, νn, νt = nanmat(), nanmat(), nanmat()
    fl, fk, fn = nanmat(), nanmat(), nanmat()
    ws = [eigenfunction(ka, j) for j in 1:nd]
    for (i, a) in enumerate(amps)
        x0 = a .* dir
        P[i, :] = x0
        if all(iszero, x0)               # the fixed point: the linear limit
            νk[i, :] = ν0
            normal_form === nothing || (νn[i, :] = ν0)
            νt[i, :] = ν0
            continue
        end
        # a degree of freedom that starts at rest has no tune of its own
        z0 = abs.(to_normal(nrm, x0))
        active = z0 .> 1e-9 * maximum(z0)
        orb = orbit(map, x0, nturns)
        head = view(orb, 1:navg, :)
        if all(isfinite, head)
            νk[i, active] = tunes(ka, head)[active]
            normal_form === nothing || (νn[i, active] = tunes(normal_form, head)[active])
        end
        all(isfinite, orb) || continue   # lost: no tracking reference
        for j in 1:nd
            active[j] || continue
            νt[i, j] = tune_naff(orb, nrm, j)
            fl[i, j] = invariant_fluctuation(x -> to_normal(nrm, x)[j], orb)
            fk[i, j] = invariant_fluctuation(ws[j], orb)
            normal_form === nothing ||
                (fn[i, j] = invariant_fluctuation(x -> normal_coordinates(normal_form, x)[j], orb))
        end
    end
    return AmplitudeScan(amps, dir, P, ν0, νk, νn, νt, fl, fk, fn, Int(nturns), navg)
end

# ---------------------------------------------------------------------------
# Phase portrait with invariant contours

"""
    PhasePortrait

Tracked orbits and contours of an invariant in the phase plane `(xⱼ, pⱼ)` of
one degree of freedom, computed by [`phase_portrait`](@ref).

Fields: `plane`; the grid `x`, `p` and `values[i, k]`, the invariant at
`(x[i], p[k])` with every other coordinate zero; `levels`, the contour levels;
`angle`, the phase `arg f` on the same grid when the observable is complex and
the angle was requested (otherwise empty); `orbits`, one matrix per orbit with
the columns `(xⱼ, pⱼ)`; and `label`, the name of the invariant.

`plot(portrait)` draws the orbits as points and the invariant as contour lines,
over the angle when it is present.

# Examples

```julia-repl
julia> f = henon_map(0.215);

julia> ka = koopman_analysis(TaylorMap(f, 2, 9));

julia> orbits = [orbit(f, [a, 0.0], 500) for a in (0.1, 0.2, 0.3)];

julia> pp = phase_portrait(ka, orbits)            # contours through each orbit's start
PhasePortrait(plane 1, 3 orbit(s), 3 contour level(s), grid 201 × 201)

julia> pp.levels                                  # the Koopman action of each orbit
3-element Vector{Float64}:
 0.005101491800811024
 0.020924147335437935
 0.04876605966738619

julia> phase_portrait(ka, orbits; angle=true)     # also the angle arg w₁
PhasePortrait(plane 1, 3 orbit(s), 3 contour level(s), grid 201 × 201, with angle)

julia> plot(pp);                                  # with CairoMakie or PlotlyJS loaded
```
"""
struct PhasePortrait
    plane::Int                         # degree of freedom j whose plane (xⱼ, pⱼ) is shown
    x::Vector{Float64}                 # grid along xⱼ
    p::Vector{Float64}                 # grid along pⱼ
    values::Matrix{Float64}            # invariant at (x[i], p[k]), every other coordinate zero
    levels::Vector{Float64}            # contour levels, ascending
    angle::Matrix{Float64}             # phase arg f on the same grid, or empty
    orbits::Vector{Matrix{Float64}}    # tracked orbits, columns (xⱼ, pⱼ), lost points dropped
    label::String                      # name of the invariant, for the legend
end

function Base.show(io::IO, pp::PhasePortrait)
    print(io, "PhasePortrait(plane ", pp.plane, ", ", length(pp.orbits), " orbit(s), ",
          length(pp.levels), " contour level(s), grid ", length(pp.x), " × ", length(pp.p),
          isempty(pp.angle) ? "" : ", with angle", ")")
end

_orbit_list(::Nothing) = Matrix{Float64}[]
_orbit_list(o::AbstractMatrix) = [Matrix{Float64}(o)]
_orbit_list(o::AbstractVector{<:AbstractMatrix}) = [Matrix{Float64}(m) for m in o]

_contour_value(v::Complex) = abs2(v) / 2
_contour_value(v::Real) = Float64(v)

function _plot_limits(lims, vals, name)
    lims === nothing || return (Float64(lims[1]), Float64(lims[2]))
    v = filter(isfinite, vals)
    isempty(v) && throw(ArgumentError("no orbit to take the $name range from: pass `$name`"))
    lo, hi = extrema(v)
    pad = hi > lo ? 0.1 * (hi - lo) : max(abs(hi), 1e-12)
    return (lo - pad, hi + pad)
end

# `levels` evenly spaced quantiles of the finite grid values
function _quantile_levels(values::AbstractMatrix, levels::Integer)
    v = sort!(filter(isfinite, vec(values)))
    isempty(v) && return Float64[]
    return unique([v[clamp(round(Int, q * length(v)), 1, length(v))]
                   for q in range(0, 1; length=levels + 2)[2:end-1]])
end

"""
    phase_portrait(ka, orbits=nothing; plane=1, angle=false, levels=nothing,
                   xlims=nothing, plims=nothing, n=201) -> PhasePortrait
    phase_portrait(f, orbits=nothing; plane=1, label="invariant", nv=nothing, …)

Tracked orbits in the phase plane `(xⱼ, pⱼ)` of degree of freedom `plane`
together with contours of an invariant on the slice through the origin (every
other coordinate zero), ready for `plot`.

The first form contours the Koopman action `|wⱼ|²/2` ([`invariant`](@ref)`(ka, plane)`).
The second takes any observable `f` of the phase-space point, such as a
[`PolyFunction`](@ref), [`approximate_invariant`](@ref)`(ka, j)` or a model
invariant like [`mcmillan_invariant`](@ref). A complex `f` is treated as an
action-angle eigenfunction: `|f|²/2` is contoured, and `angle = true` also
keeps its phase `arg f` for display behind the contours. `nv`, the number of
phase-space variables, is needed only when neither `f` (a `PolyFunction`) nor
the orbits tell it.

`orbits` is one orbit or a vector of orbits as returned by [`orbit`](@ref);
points that are not finite (lost particles) are dropped. By default the
contour levels are the values of the invariant at the starting points of the
orbits, projected on the plane, so that each contour should run through its
orbit; `levels` may instead be a vector of levels or a number of levels. The
grid has `n × n` points over `xlims × plims`, which default to the extent of
the orbits. `label` names the invariant in the legend.
"""
function phase_portrait(ka::KoopmanAnalysis, orbits=nothing; plane::Integer=1,
                        label::AbstractString="Koopman invariant", kwargs...)
    1 <= plane <= length(ka.modes) ||
        throw(ArgumentError("plane must be between 1 and $(length(ka.modes))"))
    return phase_portrait(eigenfunction(ka, plane), orbits; plane=plane, label=label,
                          nv=nvars(ka.map), kwargs...)
end

function phase_portrait(f, orbits=nothing; plane::Integer=1, angle::Bool=false,
                        levels=nothing, xlims=nothing, plims=nothing, n::Integer=201,
                        label::AbstractString="invariant", nv=nothing)
    orbs = _orbit_list(orbits)
    nv = nv !== nothing ? Int(nv) :
         !isempty(orbs) ? size(first(orbs), 2) :
         f isa PolyFunction ? nvars(f) :
         throw(ArgumentError("cannot tell the number of phase-space variables: pass `nv`"))
    1 <= plane <= nv ÷ 2 || throw(ArgumentError("plane must be between 1 and $(nv ÷ 2)"))
    all(size(o, 2) == nv for o in orbs) ||
        throw(DimensionMismatch("every orbit must have $nv columns"))
    n >= 2 || throw(ArgumentError("the grid needs n ≥ 2 points per axis"))
    cx, cp = 2plane - 1, 2plane
    inplane = [_finite_rows(o[:, [cx, cp]]) for o in orbs]
    xl = _plot_limits(xlims, reduce(vcat, (o[:, 1] for o in inplane); init=Float64[]), "xlims")
    pl = _plot_limits(plims, reduce(vcat, (o[:, 2] for o in inplane); init=Float64[]), "plims")
    xs = collect(range(xl[1], xl[2]; length=n))
    ps = collect(range(pl[1], pl[2]; length=n))
    z = zeros(nv)
    point(x, p) = (fill!(z, 0); z[cx] = x; z[cp] = p; z)
    raw = [f(point(x, p)) for x in xs, p in ps]
    values = _contour_value.(raw)
    phase = angle && eltype(raw) <: Complex ? Base.angle.(raw) : zeros(0, 0)
    lv = if levels === nothing && !isempty(inplane)
        starts = [_contour_value(f(point(o[1, 1], o[1, 2]))) for o in inplane if size(o, 1) > 0]
        sort!(unique(filter(isfinite, starts)))
    elseif levels === nothing || levels isa Integer
        _quantile_levels(values, levels === nothing ? 8 : levels)
    else
        sort!(unique(collect(Float64, levels)))
    end
    return PhasePortrait(plane, xs, ps, values, lv, phase, inplane, String(label))
end

# ---------------------------------------------------------------------------
# Tune diagram

const _ResonanceLine = NamedTuple{(:n, :k, :order, :x, :y),
                                  Tuple{Vector{Int},Int,Int,NTuple{2,Float64},NTuple{2,Float64}}}
const _Footprint = NamedTuple{(:method, :tunes),Tuple{Symbol,Matrix{Float64}}}

"""
    TuneDiagram

The working point in the plane of the two tunes, the resonance lines
`n₁ν₁ + n₂ν₂ = k` that cross the window, and optional tune footprints,
computed by [`tune_diagram`](@ref).

Fields: `tunes` (the working point), `xlims`, `ylims`, `max_order`; `lines`,
named tuples `(n, k, order, x, y)` with the segment endpoints `x = (x₁, x₂)`,
`y = (y₁, y₂)`, lowest order first, each line counted once at its lowest order;
and `footprints`, named tuples `(method, tunes)` with one row of tunes per
point (`NaN` rows mark lost points).

`plot(diagram)` draws the lines, thicker and darker for lower orders, the
footprints and the working point.

# Examples

```julia-repl
julia> F = henon_map_4d(0.21, 0.31);

julia> ka = koopman_analysis(TaylorMap(F, 4, 7));

julia> scan = amplitude_scan(ka, 0:0.02:0.1; map=F, direction=[1, 0, 0.01, 0]);

julia> td = tune_diagram(ka; footprint=scan, methods=(:koopman, :tracking))
TuneDiagram(working point [0.21, 0.31], 5 resonance line(s) up to order 5, 2 footprint(s))

julia> [(l.n, l.k) for l in td.lines]             # n₁ν₁ + n₂ν₂ = k
5-element Vector{Tuple{Vector{Int64}, Int64}}:
 ([2, 2], 1)
 ([3, 1], 1)
 ([1, -4], -1)
 ([3, -2], 0)
 ([5, 0], 1)

julia> tune_diagram([0.21, 0.31]; max_order=3, xlims=(0, 0.5), ylims=(0, 0.5))
TuneDiagram(working point [0.21, 0.31], 11 resonance line(s) up to order 3, 0 footprint(s))

julia> plot(td);                                  # with CairoMakie or PlotlyJS loaded
```
"""
struct TuneDiagram
    tunes::Vector{Float64}             # working point (ν₁, ν₂)
    xlims::NTuple{2,Float64}           # window along ν₁
    ylims::NTuple{2,Float64}           # window along ν₂
    max_order::Int                     # highest resonance order |n₁| + |n₂| drawn
    lines::Vector{_ResonanceLine}      # (n, k, order, x, y): n₁ν₁ + n₂ν₂ = k clipped to the window
    footprints::Vector{_Footprint}     # (method, tunes): one row of tunes per point, NaN rows lost
end

function Base.show(io::IO, td::TuneDiagram)
    print(io, "TuneDiagram(working point ", round.(td.tunes; digits=6), ", ",
          length(td.lines), " resonance line(s) up to order ", td.max_order, ", ",
          length(td.footprints), " footprint(s))")
end

# the segment of n₁x + n₂y = k inside the rectangle, or nothing
function _clip_line(n1, n2, k, (x0, x1), (y0, y1))
    pts = NTuple{2,Float64}[]
    tol = 1e-12 * max(x1 - x0, y1 - y0, 1.0)
    if n2 != 0
        for x in (x0, x1)
            y = (k - n1 * x) / n2
            y0 - tol <= y <= y1 + tol && push!(pts, (x, clamp(y, y0, y1)))
        end
    end
    if n1 != 0
        for y in (y0, y1)
            x = (k - n2 * y) / n1
            x0 - tol <= x <= x1 + tol && push!(pts, (clamp(x, x0, x1), y))
        end
    end
    length(pts) < 2 && return nothing
    # the two points farthest apart (corners can appear twice)
    a, b = pts[1], pts[2]
    for i in eachindex(pts), j in i+1:length(pts)
        d = hypot(pts[i][1] - pts[j][1], pts[i][2] - pts[j][2])
        d > hypot(a[1] - b[1], a[2] - b[2]) && ((a, b) = (pts[i], pts[j]))
    end
    hypot(a[1] - b[1], a[2] - b[2]) > tol || return nothing
    return (a[1], b[1]), (a[2], b[2])
end

function _resonance_lines(max_order::Integer, xlims, ylims)
    lines = _ResonanceLine[]
    (x0, x1), (y0, y1) = xlims, ylims
    for n1 in -max_order:max_order, n2 in -max_order:max_order
        ord = abs(n1) + abs(n2)
        1 <= ord <= max_order || continue
        (n1 > 0 || (n1 == 0 && n2 > 0)) || continue        # one of each ±n pair
        corners = (n1 * x0 + n2 * y0, n1 * x1 + n2 * y0, n1 * x0 + n2 * y1, n1 * x1 + n2 * y1)
        for k in ceil(Int, minimum(corners)):floor(Int, maximum(corners))
            gcd(gcd(n1, n2), k) == 1 || continue            # drawn at a lower order
            seg = _clip_line(n1, n2, k, xlims, ylims)
            seg === nothing || push!(lines, (n=[n1, n2], k=k, order=ord, x=seg[1], y=seg[2]))
        end
    end
    sort!(lines; by=l -> l.order)
    return lines
end

_working_point(t::AbstractVector{<:Real}) = collect(Float64, t)
_working_point(s::AmplitudeScan) = s.linear_tunes
_working_point(x) = collect(Float64, linear_tunes(x))

_footprint_list(::Nothing) = AmplitudeScan[]
_footprint_list(s::AmplitudeScan) = [s]
_footprint_list(v::AbstractVector{AmplitudeScan}) = collect(v)
_footprint_list(m::AbstractMatrix{<:Real}) = Matrix{Float64}(m)

function _footprints(scans::Vector{AmplitudeScan}, methods)
    out = _Footprint[]
    for s in scans
        length(s.linear_tunes) == 2 ||
            throw(ArgumentError("a tune footprint needs two degrees of freedom"))
        for m in methods
            m in (:koopman, :normal_form, :tracking) || throw(ArgumentError(
                "footprint method must be :koopman, :normal_form or :tracking, got :$m"))
            t = getfield(s, m)
            any(isfinite, t) && push!(out, (method=m, tunes=copy(t)))
        end
    end
    return out
end

function _footprints(m::Matrix{Float64}, _methods)
    size(m, 2) == 2 || throw(DimensionMismatch("a footprint matrix needs two columns (ν₁, ν₂)"))
    return [(method=:footprint, tunes=m)]
end

"""
    tune_diagram(x; max_order=5, footprint=nothing, methods=(:koopman,),
                 xlims=nothing, ylims=nothing) -> TuneDiagram

The resonance lines `n₁ν₁ + n₂ν₂ = k` with `|n₁| + |n₂| ≤ max_order` around a
working point with two degrees of freedom, and optional tune footprints, ready
for `plot`.

`x` gives the working point: a tune vector, a [`LinearNormalization`](@ref), a
[`KoopmanAnalysis`](@ref), a [`NormalForm`](@ref) or an [`AmplitudeScan`](@ref)
(which is then also the footprint). `footprint` is an `AmplitudeScan`, a vector
of them (for example scans along `x₁`, `x₂` and the diagonal), or a matrix with
one row `(ν₁, ν₂)` per point; from a scan, `methods` selects the tunes drawn
(`:koopman`, `:normal_form`, `:tracking`). The window defaults to the working
point and footprints with a margin of at least `0.02`; widen it with `xlims`
and `ylims` to see more resonances.

Tunes keep the signed convention of the package, in `(-1/2, 1/2]`; the set of
resonance lines is symmetric under `νⱼ → -νⱼ`, so the diagram is correct in any
window.
"""
function tune_diagram(x; max_order::Integer=5, footprint=nothing, methods=(:koopman,),
                      xlims=nothing, ylims=nothing)
    wp = _working_point(x)
    length(wp) == 2 || throw(ArgumentError(
        "a tune diagram needs two degrees of freedom, got $(length(wp))"))
    max_order >= 1 || throw(ArgumentError("max_order must be positive"))
    fsrc = footprint === nothing && x isa AmplitudeScan ? x : footprint
    fps = _footprints(_footprint_list(fsrc), methods)
    function window(lims, c)
        lims === nothing || return (Float64(lims[1]), Float64(lims[2]))
        v = vcat([wp[c]], (filter(isfinite, f.tunes[:, c]) for f in fps)...)
        lo, hi = extrema(v)
        pad = max(0.02, 0.25 * (hi - lo))
        return (lo - pad, hi + pad)
    end
    xl, yl = window(xlims, 1), window(ylims, 2)
    return TuneDiagram(wp, xl, yl, Int(max_order), _resonance_lines(max_order, xl, yl), fps)
end

# ---------------------------------------------------------------------------
# Frequency map

const _DIFFUSION_LABEL = "log₁₀ |Δν|"

"""
    FrequencyMap

The tunes of a set of starting points and their change along the orbits,
computed by [`frequency_map`](@ref).

Fields:

- `points`: the starting points, in the shape they were given (a vector, or an
  array such as a grid);
- `tunes`: the NAFF tunes over the first half of each orbit, in `(-1/2, 1/2]`,
  an array of the shape of `points` with one more dimension for the plane
  (`tunes[i, j, k]` is the tune of plane `k` at the point `points[i, j]`);
- `diffusion`: `log₁₀(|Δν| + 10⁻¹⁶)`, with `Δν` the change of the tunes from
  the first half of the orbit to the second, over all planes, in the shape of
  `points`;
- `nturns`: the turns tracked;
- `grid`: when `points` is a matrix of points that vary in one coordinate along
  each dimension, `((c₁, c₂), (values₁, values₂))`; else `nothing`;
- `xlims`, `ylims`, `max_order`, `lines`: the window of the first two tunes and
  the resonance lines in it, as in [`TuneDiagram`](@ref).

Lost points have `NaN` tunes and diffusion. `plot(fm)` draws the diffusion over
the starting grid (when `grid` is set) and the tunes coloured by it, with the
resonance lines.
"""
struct FrequencyMap{D,E}
    points::Array{Vector{Float64},D}   # starting points, in the shape given
    tunes::Array{Float64,E}            # NAFF tunes, first half of each orbit; last dimension: plane
    diffusion::Array{Float64,D}        # log₁₀(|Δν| + 10⁻¹⁶) between the two halves; NaN if lost
    nturns::Int                        # turns tracked per point
    grid::Union{Nothing,Tuple{NTuple{2,Int},NTuple{2,Vector{Float64}}}}  # (coordinates, values) of a 2-D grid
    xlims::NTuple{2,Float64}           # window along ν₁ (with one plane: along the starting coordinate)
    ylims::NTuple{2,Float64}           # window along ν₂ (with one plane: along ν₁)
    max_order::Int                     # highest resonance order drawn
    lines::Vector{_ResonanceLine}      # resonance lines in the window of (ν₁, ν₂)
end

function Base.show(io::IO, fm::FrequencyMap)
    print(io, "FrequencyMap(", length(fm.points), " starting points, ",
          count(isfinite, fm.diffusion), " kept, ", fm.nturns, " turns, ",
          size(fm.tunes, ndims(fm.tunes)), " plane(s))")
end

# the two coordinates and their values when the points form a grid, one coordinate
# increasing along each dimension of the matrix
function _point_grid(pts::AbstractArray)
    (ndims(pts) == 2 && all(>=(2), size(pts))) || return nothing
    p0 = pts[1, 1]
    c1 = findfirst(c -> pts[2, 1][c] != p0[c], eachindex(p0))
    c2 = findfirst(c -> pts[1, 2][c] != p0[c], eachindex(p0))
    (c1 === nothing || c2 === nothing || c1 == c2) && return nothing
    xs, ys = [p[c1] for p in pts[:, 1]], [p[c2] for p in pts[1, :]]
    (issorted(xs) && issorted(ys) && allunique(xs) && allunique(ys)) || return nothing
    all(pts[i, j][c1] == xs[i] && pts[i, j][c2] == ys[j] for i in axes(pts, 1), j in axes(pts, 2)) ||
        return nothing
    return ((c1, c2), (xs, ys))
end

# with one plane, the tune is drawn against the starting coordinate that varies most
function _tune_coordinate(pts::AbstractArray{<:AbstractVector})
    P = reduce(hcat, vec(pts))
    return argmax([maximum(P[c, :]) - minimum(P[c, :]) for c in axes(P, 1)])
end

function _padded(v, minpad)
    w = filter(isfinite, v)
    isempty(w) && return (-0.5, 0.5)
    lo, hi = extrema(w)
    pad = max(minpad, 0.05 * (hi - lo))
    return (lo - pad, hi + pad)
end

# whole decades around the finite diffusion values, for the colour scale
function _diffusion_range(fm::FrequencyMap)
    v = filter(isfinite, fm.diffusion)
    isempty(v) && return (-10.0, 0.0)
    lo, hi = floor(minimum(v)), ceil(maximum(v))
    return hi > lo ? (lo, hi) : (lo, lo + 1)
end

# Shared by frequency_map and orbit_view. Ignore only planes that are
# stationary over both windows, including constant nonzero offsets.
function _half_orbit_tunes!(tunes, o, h, window)
    # Rotations can flip the sign of zero, so compare with ==.
    stationary(k) = all(==(o[1, k]), view(o, 1:2h, k))
    js = [j for j in eachindex(tunes) if !stationary(2j-1) || !stationary(2j)]
    isempty(js) && return NaN
    a = tune_naff(view(o, 1:h, :), js; window=window)
    b = tune_naff(view(o, h+1:2h, :), js; window=window)
    tunes[js] = a
    return log10(norm(tune_difference(a, b)) + 1e-16)
end

"""
    frequency_map(M, points; nturns=2048, bound=Inf, survival=0, max_order=5,
                  window=2) -> FrequencyMap

Frequency map analysis of the map `M`: each starting point is tracked for
`nturns` turns, the tunes of all planes are found by NAFF on the first and the
second half of the orbit, and their change `Δν` ([`tune_difference`](@ref),
combined over the planes) measures how far the orbit is from a torus: it is
small on a regular orbit, where it falls fast with the number of turns (to
`10⁻¹⁰` and below in a thousand turns or so), larger near resonances and in
chaotic layers. A stationary plane has no tune (NaN) and is omitted
from the difference. If no plane moves, diffusion is also NaN.

`points` is a vector or an array of starting points (for example a grid
`[[x, 0, y, 0] for x in xs, y in ys]`), and the result keeps its shape. A point
is lost (`NaN`) when its orbit leaves `bound` (as in [`survives`](@ref)) within
the tracked turns, or within `survival` turns when that is longer. `max_order`
sets the resonance lines drawn by `plot`, and `window` is the NAFF window.

# Examples

```julia-repl
julia> f = henon_map_4d(0.18, 0.405);

julia> fm = frequency_map(f, [[x, 0, y, 0] for x in -0.03:0.01:0.03, y in 0.01:0.02:0.07]; nturns=1024, bound=1.0)
FrequencyMap(28 starting points, 16 kept, 1024 turns, 2 plane(s))

julia> fm.tunes[3, 1, :], fm.diffusion[3, 1]       # at (x, y) = (-0.01, 0.01)
([0.18005690656504741, 0.4050884681238472], -10.678885136840877)

julia> plot(fm);                                     # with CairoMakie or PlotlyJS loaded
```
"""
function frequency_map(M, points::AbstractArray{<:AbstractVector}; nturns::Integer=2048,
                       bound::Real=Inf, survival::Integer=0, max_order::Integer=5,
                       window::Integer=2)
    nturns >= 32 || throw(ArgumentError("nturns must be at least 32"))
    isempty(points) && throw(ArgumentError("no starting points"))
    pts = map(p -> collect(Float64, p), points)
    nv = length(first(pts))
    (iseven(nv) && all(p -> length(p) == nv, pts)) ||
        throw(DimensionMismatch("the starting points need the same even number of coordinates"))
    N, h = nv ÷ 2, nturns ÷ 2
    tunes = fill(NaN, size(pts)..., N)
    diffusion = fill(NaN, size(pts))
    for I in CartesianIndices(pts)
        z = pts[I]
        all(x -> isfinite(x) && abs(x) <= bound, z) || continue
        o = orbit(M, z, nturns; bound=bound)
        size(o, 1) == nturns + 1 || continue
        survival > nturns && !survives(M, o[end, :], survival - nturns; bound=bound) && continue
        diffusion[I] = _half_orbit_tunes!(view(tunes, I, :), o, h, window)
    end
    grid = _point_grid(pts)
    T = reshape(tunes, :, N)
    if N >= 2
        xl, yl = _padded(T[:, 1], 0.002), _padded(T[:, 2], 0.002)
        lines = _resonance_lines(max_order, xl, yl)
    else
        c = _tune_coordinate(pts)
        xl, yl = _padded([p[c] for p in vec(pts)], 0.0), _padded(T[:, 1], 0.002)
        lines = _ResonanceLine[]
    end
    return FrequencyMap(pts, tunes, diffusion, Int(nturns), grid, xl, yl, Int(max_order), lines)
end

# ---------------------------------------------------------------------------
# The working point among the resonances

const _NearResonance = NamedTuple{(:n, :k, :order, :distance, :point),
                                  Tuple{Vector{Int},Int,Int,Float64,Vector{Float64}}}
const _DistanceWindow = NamedTuple{(:xlims, :ylims, :nu1, :nu2, :distance, :lines),
                                   Tuple{NTuple{2,Float64},NTuple{2,Float64},Vector{Float64},
                                         Vector{Float64},Matrix{Float64},Vector{_ResonanceLine}}}

# Shading of the distance from the nearest resonance: one hue, white on a
# resonance to green far from every resonance. The darkest step keeps black
# text and markers legible (contrast 6.6 : 1).
const _DISTANCE_COLORS = ["#ffffff", "#e0f0ea", "#b3dbca", "#7fc0a5", "#4e9f80"]

# legend label of a nearby resonance: "3ν₁ − 2ν₂ = 0, Δ = 0.01"
_near_label(r) = _resonance_label(r.n, r.k) * ", Δ = " * string(round(r.distance; sigdigits=2))

const _DISTANCE_LABEL = "Δ to the nearest resonance"

# panel titles, needed only when the zoom is drawn beside the whole window
function _window_title(d, i::Integer)
    length(d.windows) < 2 && return ""
    return i == 1 ? "resonances up to order " * string(d.max_order) : "around the working point"
end

# with one degree of freedom, the height of the numbered markers: on the
# resonance lines, in the headroom above the distance profile
_marker_height(w) = w.ylims[1] + 0.955 * (w.ylims[2] - w.ylims[1])

# Δ of the nearest resonance at the working point itself
_working_point_distance(d) = _resonance_distance(d.tunes, _resonance_vectors(length(d.tunes),
                                                                             d.max_order))

# the half cell of signed tunes that holds ν, or the given limits
_cell_limits(::Nothing, ν::Real) = ν < 0 ? (-0.5, 0.0) : (0.0, 0.5)
_cell_limits(lims, ::Real) = (Float64(lims[1]), Float64(lims[2]))

# half-width of the zoom on the working point: room for the nearest resonances
function _zoom_halfwidth(zoom, wp, near)
    zoom === false && return 0.0
    (zoom === nothing || zoom === true) || return Float64(zoom)
    far = maximum((maximum(abs, r.point .- wp) for r in near); init=0.0)
    return max(0.01, 2.5 * far)
end

# the distance from the nearest resonance on an m × m grid over a region of the
# tune plane, with the resonance lines crossing it
function _distance_window(ns, max_order, xl, yl, m)
    g1, g2 = collect(range(xl...; length=m)), collect(range(yl...; length=m))
    dist = [_resonance_distance((a, b), ns) for a in g1, b in g2]
    return _DistanceWindow((xl, yl, g1, g2, dist, _resonance_lines(max_order, xl, yl)))
end

"""
    WorkingPointDiagram

The working point among the resonances, with the distance from the nearest
resonance everywhere around it, computed by [`working_point_diagram`](@ref).
It shows how much room the working point has, and where in the tune plane
(or along the tune axis) there is more.

The distance from the resonance `n · ν = k` is `Δ = |n · ν - k|`, the measure
of [`resonance_table`](@ref). It is the quantity in the small denominators of
the Koopman analysis and the normal form, `|λᵅ - λⱼ| = 2 sin(π Δ)`, so the
`min_denominator` of an analysis is `2 sin(π Δ)` for the nearest resonance
that the map drives within the truncation order (one it does not drive, for
example by symmetry, leaves no denominator). The distance along the diagram is
`Δ / |n|`.

Fields:

- `tunes`: the working point, one tune per degree of freedom (one or two);
- `max_order`: the resonances considered have `1 ≤ Σ|nⱼ| ≤ max_order`;
- `windows`: the regions drawn, as named tuples
  `(xlims, ylims, nu1, nu2, distance, lines)`. With two degrees of freedom the
  first is the whole window of the tune plane and the second, if present, a
  zoom on the working point; `distance[i, k]` is `Δ` of the nearest resonance
  at the tunes `(nu1[i], nu2[k])`, and `lines` are the resonances as segments
  `(n, k, order, x, y)` clipped to the region, lowest order first. With one
  degree of freedom there is one window: `xlims` is the range of `ν₁`, `ylims`
  that of the distance, `nu2` is empty, `distance` has one column (the
  distance at `nu1[i]`) and `lines` are vertical segments at `ν₁ = k/n₁`;
- `nearest`: the resonances closest to the working point, nearest first, as
  named tuples `(n, k, order, distance, point)`, where `point` is the closest
  point of the resonance to the working point.

`plot(diagram)` shades each window by the distance, draws the resonance lines
and the working point, and in the zoom (or along the tune axis) joins the
working point to each of the nearest resonances with a dashed line. Each of
them is numbered, at the end of its dashed line in the zoom and at the top of
its line along the tune axis, and the legend gives the resonance and its
distance for each number.

# Examples

```julia-repl
julia> wpd = working_point_diagram([0.21, 0.31])
WorkingPointDiagram(working point [0.21, 0.31], resonances up to order 5, nearest 3ν₁ − 2ν₂ = 0 at distance 0.01)

julia> [(r.n, r.k, round(r.distance; digits=4)) for r in wpd.nearest]
3-element Vector{Tuple{Vector{Int64}, Int64, Float64}}:
 ([3, -2], 0, 0.01)
 ([1, -4], -1, 0.03)
 ([2, 2], 1, 0.04)

julia> wpd.nearest[1].point                            # closest point of 3ν₁ − 2ν₂ = 0
2-element Vector{Float64}:
 0.20769230769230768
 0.31153846153846154

julia> [w.xlims for w in wpd.windows]                  # the half cell, then the zoom
2-element Vector{Tuple{Float64, Float64}}:
 (0.0, 0.5)
 (0.185, 0.235)

julia> ka = koopman_analysis(TaylorMap(henon_map(0.215), 2, 9));

julia> working_point_diagram(ka; max_order=6)          # one degree of freedom
WorkingPointDiagram(working point [0.215], resonances up to order 6, nearest 5ν₁ = 1 at distance 0.075)

julia> plot(wpd);                                      # with CairoMakie or PlotlyJS loaded
```
"""
struct WorkingPointDiagram
    tunes::Vector{Float64}             # working point, one tune per degree of freedom (one or two)
    max_order::Int                     # resonances n · ν = k with 1 ≤ Σ|nⱼ| ≤ max_order
    windows::Vector{_DistanceWindow}   # (xlims, ylims, nu1, nu2, distance, lines): whole window, then the zoom
    nearest::Vector{_NearResonance}    # (n, k, order, distance, point): closest resonances, nearest first
end

function Base.show(io::IO, d::WorkingPointDiagram)
    print(io, "WorkingPointDiagram(working point ", round.(d.tunes; digits=6),
          ", resonances up to order ", d.max_order)
    if !isempty(d.nearest)
        r = d.nearest[1]
        print(io, ", nearest ", _resonance_label(r.n, r.k), " at distance ",
              round(r.distance; sigdigits=3))
    end
    print(io, ")")
end

"""
    working_point_diagram(x; max_order=5, nearest=3, xlims=nothing, ylims=nothing,
                          zoom=nothing, n=nothing) -> WorkingPointDiagram

The working point among the resonances `n · ν = k` with `Σ|nⱼ| ≤ max_order`,
with the distance `Δ = |n · ν - k|` from the nearest resonance computed over
the whole window, ready for `plot`. It is meant for choosing a working point:
the shading shows how far the working point is from every resonance and where
the tune plane has more room, and the `nearest` closest resonances are marked
with their distances.

`x` gives the working point, with one or two degrees of freedom: a tune vector,
a [`LinearNormalization`](@ref), a [`KoopmanAnalysis`](@ref), a
[`NormalForm`](@ref) or an [`AmplitudeScan`](@ref).

The window defaults to the half cell of signed tunes that holds the working
point, `(0, 1/2)` or `(-1/2, 0)` in each tune; the diagram repeats with period
1 and is mirror-symmetric about the integers and half-integers. `xlims` and
`ylims` change it. With two degrees of freedom a second window zooms on the
working point, a square of half-width `zoom` around it; by default it is wide
enough to show the nearest resonances, and `zoom = false` leaves it out. With
one degree of freedom the diagram is the tune axis with the resonances
`ν₁ = k/n₁` and the distance profile over it, and `ylims` sets the range of the
distance. The distance is evaluated on `n × n` grid points (default 201) per
window for two degrees of freedom and on `n` points (default 1001) for one.

A Koopman analysis or normal form at truncation order `N` meets the
resonances of order up to `N + 1`, and divides by `2 sin(π Δ)` for those the
map drives, so `max_order = N + 1` shows every resonance that can limit that
analysis. See [`tune_diagram`](@ref) for
tune footprints around a chosen working point, and [`resonance_table`](@ref)
for the same distances as a table.
"""
function working_point_diagram(x; max_order::Integer=5, nearest::Integer=3, xlims=nothing,
                               ylims=nothing, zoom=nothing, n=nothing)
    wp = _working_point(x)
    nd = length(wp)
    nd in (1, 2) || throw(ArgumentError(
        "a working-point diagram needs one or two degrees of freedom, got $nd"))
    max_order >= 1 || throw(ArgumentError("max_order must be positive"))
    nearest >= 0 || throw(ArgumentError("nearest must be non-negative"))
    ns = _resonance_vectors(nd, max_order)

    # each resonance once, at its lowest order (gcd of n and k equal to 1), with the
    # foot of the perpendicular from the working point on n · ν = k
    near = _NearResonance[]
    for v in ns
        s = dot(v, wp)
        k = round(Int, s)
        gcd([v; k]) == 1 || continue
        push!(near, (n=v, k=k, order=sum(abs, v), distance=abs(s - k),
                     point=wp .- ((s - k) / dot(v, v)) .* v))
    end
    sort!(near; by=r -> (r.distance, r.order))
    near = near[1:min(Int(nearest), length(near))]

    xl = _cell_limits(xlims, wp[1])
    if nd == 2
        m = n === nothing ? 201 : Int(n)
        windows = [_distance_window(ns, max_order, xl, _cell_limits(ylims, wp[2]), m)]
        h = _zoom_halfwidth(zoom, wp, near)
        lims(c) = (round(c - h; digits=10), round(c + h; digits=10))
        h > 0 && push!(windows, _distance_window(ns, max_order, lims(wp[1]), lims(wp[2]), m))
    else
        m = n === nothing ? 1001 : Int(n)
        g1 = collect(range(xl...; length=m))
        dist = reshape([_resonance_distance((a,), ns) for a in g1], :, 1)
        yl = ylims === nothing ? (0.0, 1.1 * maximum(dist)) : (Float64(ylims[1]), Float64(ylims[2]))
        lines = _ResonanceLine[]
        for o in 1:max_order, k in ceil(Int, o * xl[1]):floor(Int, o * xl[2])
            gcd(o, k) == 1 && push!(lines, (n=[o], k=k, order=o, x=(k / o, k / o), y=yl))
        end
        windows = [_DistanceWindow((xl, yl, g1, Float64[], dist, lines))]
    end
    return WorkingPointDiagram(wp, Int(max_order), windows, near)
end

# ---------------------------------------------------------------------------
# Action and angle along an orbit

const _ActionSeries = NamedTuple{(:method, :angle, :action, :deviation),
                                 Tuple{Symbol,Vector{Float64},Vector{Float64},Vector{Float64}}}

"""
    ActionAngle

Action and angle of one degree of freedom along a tracked orbit, from the
linear normal coordinate and from the nonlinear eigenfunctions, computed by
[`action_angle`](@ref).

Fields: `plane`, `turns` (the turn number of each point kept) and `series`,
named tuples `(method, angle, action, deviation)` with `angle = arg f`,
`action = |f|²/2` and `deviation = action / mean(action) - 1` per turn, for
`f` the linear `zⱼ` (`:linear`), the Koopman `wⱼ` (`:koopman`) and the
normal-form `ζⱼ` (`:normal_form`).

`plot(aa)` draws the relative deviation of each action against its angle: a
flat line for an exact invariant, a curve whose harmonics show the residual
resonance driving otherwise.

# Examples

```julia-repl
julia> f = henon_map(0.215);

julia> m = TaylorMap(f, 2, 9);

julia> aa = action_angle(koopman_analysis(m), orbit(f, [0.2, 0.0], 500); normal_form=normal_form(m))
ActionAngle(plane 1, 501 turns, linear, Koopman, normal form)

julia> [s.method => maximum(abs, s.deviation) for s in aa.series]   # largest relative change
3-element Vector{Pair{Symbol, Float64}}:
      :linear => 0.13653857397919877
     :koopman => 7.875855690175904e-6
 :normal_form => 7.3514961198561934e-6

julia> plot(aa);                                  # with CairoMakie or PlotlyJS loaded
```
"""
struct ActionAngle
    plane::Int                         # degree of freedom j
    turns::Vector{Int}                 # turn number of each point kept
    series::Vector{_ActionSeries}      # (method, angle, action, deviation), one per method
end

function Base.show(io::IO, aa::ActionAngle)
    print(io, "ActionAngle(plane ", aa.plane, ", ", length(aa.turns), " turns, ",
          join((_method_label(s.method) for s in aa.series), ", "), ")")
end

"""
    action_angle(ka, orbit; plane=1, normal_form=nothing, linear=true) -> ActionAngle

Action `|f|²/2` and angle `arg f` along `orbit` (rows are turns, as from
[`orbit`](@ref)) for the Koopman eigenfunction `wⱼ` of degree of freedom
`plane`, for the linear normal coordinate `zⱼ` (unless `linear = false`) and
for the normal-form coordinate `ζⱼ` when `normal_form` is given. Rows that are
not finite are dropped. Ready for `plot`; the linear action varies far more
than the nonlinear ones, so `linear = false` shows the residual structure of
the latter.
"""
function action_angle(ka::KoopmanAnalysis, orbit::AbstractMatrix; plane::Integer=1,
                      normal_form::Union{Nothing,NormalForm}=nothing, linear::Bool=true)
    1 <= plane <= length(ka.modes) ||
        throw(ArgumentError("plane must be between 1 and $(length(ka.modes))"))
    size(orbit, 2) == nvars(ka.map) ||
        throw(DimensionMismatch("the orbit must have $(nvars(ka.map)) columns"))
    keep = [i for i in axes(orbit, 1) if all(isfinite, view(orbit, i, :))]
    rows = [view(orbit, i, :) for i in keep]
    fs = Pair{Symbol,Any}[]
    nrm = ka.normalization
    linear && push!(fs, :linear => (x -> to_normal(nrm, x)[plane]))
    push!(fs, :koopman => eigenfunction(ka, plane))
    normal_form === nothing ||
        push!(fs, :normal_form => (x -> normal_coordinates(normal_form, x)[plane]))
    series = _ActionSeries[]
    for (m, f) in fs
        v = ComplexF64[f(r) for r in rows]
        J = abs2.(v) ./ 2
        μ = isempty(J) ? NaN : sum(J) / length(J)
        push!(series, (method=m, angle=angle.(v), action=J, deviation=J ./ μ .- 1))
    end
    return ActionAngle(Int(plane), keep .- first(axes(orbit, 1)), series)
end

# ---------------------------------------------------------------------------
# Orbits in three dimensions

# Shading of a phase-space coordinate, a deviation from the fixed point: blue
# below zero and red above, through the gray of the linear reference at zero;
# every step is dark enough to stay visible on a white background.
const _COORDINATE_COLORS = ["#1f4e8c", "#5b86c2", "#898781", "#d27a5a", "#a3361f"]

# starting points: one point or a collection of points
_start_list(z::AbstractVector{<:Real}) = [collect(Float64, z)]
_start_list(zs) = [collect(Float64, z) for z in zs]

# the rows of an orbit before its first point that is not finite
function _finite_head(o::Matrix{Float64})
    k = findfirst(i -> !all(isfinite, view(o, i, :)), axes(o, 1))
    return k === nothing ? o : o[1:k-1, :]
end

# numbers in labels, with a minus sign: "(0.1, 0, −0.05, 0)"
_signed(s::AbstractString) = replace(s, '-' => '−')
function _point_label(z::AbstractVector)
    g(v) = (r = round(v; sigdigits=4); isinteger(r) && abs(r) < 1e15 ? string(Int(r)) : string(r))
    return _signed("(" * join((g(v) for v in z), ", ") * ")")
end

# the orbits, cut at their first point that is not finite and at nturns turns
function _orbit_rows(orbits, nturns)
    orbs = [_finite_head(o) for o in _orbit_list(orbits)]
    isempty(orbs) && throw(ArgumentError("no orbits"))
    nv = size(first(orbs), 2)
    all(o -> size(o, 2) == nv, orbs) ||
        throw(DimensionMismatch("every orbit must have the same number of columns"))
    all(o -> size(o, 1) >= 1, orbs) || throw(ArgumentError("an orbit does not start at a finite point"))
    T = nturns === nothing ? maximum(o -> size(o, 1), orbs) - 1 : Int(nturns)
    T >= 0 || throw(ArgumentError("nturns must not be negative"))
    return [o[1:min(end, T + 1), :] for o in orbs], nv, T
end

"""
    OrbitView

Tracked orbits in three phase-space coordinates, with a fourth as colour, and
the tunes of each orbit, computed by [`orbit_view`](@ref).

Fields:

- `coordinates`, the indices of the coordinates on the three axes, and
  `color`, that of the coordinate shown as colour, in `(x₁, p₁, x₂, p₂, …)`;
- `orbits`: one matrix per orbit, rows are turns, with every coordinate, up to
  its first point that is not finite;
- `lost`: whether each orbit was lost before `nturns` turns;
- `nturns`: the turns tracked;
- `tunes`: one row per orbit, the NAFF tunes of every degree of freedom over
  the first half of the orbit, in `(-1/2, 1/2]`; `NaN` for a lost orbit and for
  a degree of freedom at rest (both its coordinates constant over the two halves);
- `diffusion`: `log₁₀(|Δν| + 10⁻¹⁶)`, with `Δν` the change of the tunes from
  the first half of the orbit to the second, as in [`FrequencyMap`](@ref);
- `colorrange`: `(-m, m)`, with `m` the largest `|z[color]|` over the orbits
  that were not lost and the starting points of those that were.

`plot(v)` draws each orbit in its own 3-D axis, side by side, with its starting
point, tunes and diffusion in the title and one colour bar for all.

# Examples

```julia-repl
julia> F = henon_map_4d(0.282, 0.6135);

julia> starts = [[0.1, 0.0, 0.1, 0.0], [0.037, 0.0, 0.19, 0.0], [0.4, 0.0, 0.4, 0.0]];

julia> v = orbit_view(F, starts; bound=1.0)
OrbitView(3 orbit(s) in (x₁, p₁, x₂) coloured by p₂, 4096 turns, 1 lost)

julia> v.tunes                                      # NAFF over the first 2048 turns
3×2 Matrix{Float64}:
   0.283825   -0.386586
   0.220931   -0.389535
 NaN         NaN

julia> v.diffusion
3-element Vector{Float64}:
 -10.713523986397854
 -14.243432426078027
 NaN

julia> v.tunes[2, 1] - 2v.tunes[2, 2]               # the second orbit is locked to ν₁ − 2ν₂ = 1
1.000000000000017

julia> size(v.orbits[3], 1) - 1                     # the third leaves the bound after 44 turns
44

julia> plot(v);                                     # with CairoMakie or PlotlyJS loaded
```
"""
struct OrbitView
    coordinates::NTuple{3,Int}         # indices of the phase-space coordinates on the three axes
    color::Int                         # index of the phase-space coordinate shown as colour
    orbits::Vector{Matrix{Float64}}    # tracked orbits, every coordinate, up to the first non-finite point
    lost::Vector{Bool}                 # lost before nturns turns
    nturns::Int                        # turns tracked
    tunes::Matrix{Float64}             # NAFF tunes over the first half, one row per orbit; NaN: lost or at rest
    diffusion::Vector{Float64}         # log₁₀(|Δν| + 10⁻¹⁶) between the two halves; NaN if lost
    colorrange::NTuple{2,Float64}      # (-m, m), m the largest |z[color]| over the orbits kept and lost starts
end

function Base.show(io::IO, v::OrbitView)
    print(io, "OrbitView(", length(v.orbits), " orbit(s) in (",
          join(_coordinate_name.(v.coordinates), ", "), ") coloured by ",
          _coordinate_name(v.color), ", ", v.nturns, " turns, ", count(v.lost), " lost)")
end

"""
    orbit_view(M, starts; nturns=4096, bound=Inf, coordinates=(1, 2, 3), color=nothing,
               window=2) -> OrbitView
    orbit_view(orbits; nturns=nothing, coordinates=(1, 2, 3), color=nothing, window=2)

Orbits of a map with two or more degrees of freedom in three phase-space
coordinates, with a fourth as colour, and the tunes of each orbit, ready for
`plot`. A regular orbit of a 4-D map fills a torus, which shows as a
surface; an orbit locked to a resonance fills a thinner tube, and a chaotic one
a volume.

The first form tracks the starting points `starts` (one point or a vector of
points) for `nturns` turns with [`orbit`](@ref), stopping where an orbit leaves
`bound` (by default where it overflows). The second takes tracked orbits (rows
are turns), cuts each at its first point that is not finite and at `nturns`
turns, and counts an orbit as lost when it is then shorter than `nturns + 1`
rows; by default `nturns` is the length of the longest orbit.

`coordinates` are the indices of the coordinates on the three axes in
`(x₁, p₁, x₂, p₂, …)`, and `color` is that of the coordinate shown as colour,
by default the first one not on an axis: `p₂` for the default axes
`(x₁, p₁, x₂)`.

A lost orbit runs off on its last turns, and with the default `bound` those
turns fill its panel: a `bound` around the stable region (`bound = 1.0` for the
4-D Hénon map near the origin) keeps the panel on the escape.

For every orbit that was not lost, the tunes of all degrees of freedom come
from NAFF on the first half of the orbit and again on the second half, as in
[`frequency_map`](@ref), which gives the same tunes and diffusion for the same
even `nturns`. A degree of freedom whose coordinates stay exactly zero has no
tune (`NaN`) and is left out of the diffusion. `window` is the NAFF window.
"""
function orbit_view(M, starts; nturns::Integer=4096, bound::Real=Inf, kwargs...)
    nturns >= 0 || throw(ArgumentError("nturns must not be negative"))
    zs = _start_list(starts)
    isempty(zs) && throw(ArgumentError("no starting points"))
    return orbit_view([orbit(M, z, nturns; bound=bound) for z in zs]; nturns=nturns, kwargs...)
end

function orbit_view(orbits; nturns=nothing, coordinates=(1, 2, 3), color=nothing,
                    window::Integer=2)
    orbs, nv, T = _orbit_rows(orbits, nturns)
    (iseven(nv) && nv >= 4) || throw(ArgumentError(
        "an orbit view needs two or more degrees of freedom (4 or more coordinates), got $nv"))
    cs = Tuple(Int.(coordinates))
    (length(cs) == 3 && allunique(cs) && all(c -> 1 <= c <= nv, cs)) ||
        throw(ArgumentError("coordinates must be three different indices in 1:$nv"))
    col = color === nothing ? first(c for c in 1:nv if !(c in cs)) : Int(color)
    1 <= col <= nv || throw(ArgumentError("color must be an index in 1:$nv"))
    N = nv ÷ 2
    lost = [size(o, 1) < T + 1 for o in orbs]
    tunes = fill(NaN, length(orbs), N)
    diffusion = fill(NaN, length(orbs))
    for (i, o) in enumerate(orbs)
        h = size(o, 1) ÷ 2
        (lost[i] || h < 16) && continue
        diffusion[i] = _half_orbit_tunes!(view(tunes, i, :), o, h, window)
    end
    # a lost orbit runs off on its last turns: only its start counts for the colours
    m = maximum(maximum(abs, view(o, lost[i] ? (1:1) : (:), col)) for (i, o) in enumerate(orbs))
    crange = m > 0 ? (-m, m) : (-1.0, 1.0)
    return OrbitView(cs, col, orbs, lost, T, tunes, diffusion, crange)
end

# title of the panel of orbit i: its start, then its tunes and diffusion, or its loss
function _orbit_title(v::OrbitView, i::Integer)
    o = v.orbits[i]
    head = "start " * _point_label(view(o, 1, :))
    if v.lost[i]
        n = size(o, 1) - 1
        return head * "\nlost after " * string(n) * (n == 1 ? " turn" : " turns")
    end
    ν = view(v.tunes, i, :)
    all(isnan, ν) && return head
    t(x) = isnan(x) ? "–" : string(round(x; digits=6))
    return head * "\n" * _signed("ν = (" * join(t.(ν), ", ") * "), log₁₀ |Δν| = " *
                                 string(round(v.diffusion[i]; digits=1)))
end

# ---------------------------------------------------------------------------
# Poincaré sections

"""
    PoincareSection

The points of tracked orbits on a surface of section, computed by
[`poincare_section`](@ref): the turns at which every degree of freedom `k`
other than `plane` is close to `pₖ = 0` with `xₖ > 0` by default, for the plane
`(xⱼ, pⱼ)` of degree of freedom `j = plane`.

Fields: `plane`; `width`, the half-width of each slab `|pₖ| ≤ width ⋅ max |pₖ|`,
relative to the largest `|pₖ|` on the orbit; `points`, one matrix per orbit
with its points on the section, every coordinate, one point per row; `turns`,
the turn number of each point; `scale`, the largest `|pₖ|` on each orbit (row)
for each degree of freedom `k` (column); `tracked`, the turns each orbit was
tracked, fewer than `nturns` for a lost orbit; `nturns`.

`dims` selects the plot dimension. In 4-D, `dims=3` adds the position of
the other plane as the third axis. `positive` controls the sign cut.

# Examples

```julia-repl
julia> F = henon_map_4d(0.282, 0.6135);

julia> s = poincare_section(F, [[0.1, 0.0, 0.1, 0.0], [0.2, 0.0, 0.2, 0.0]])
PoincareSection(plane 1, 2 orbit(s), 763 point(s) on p₂ = 0, x₂ > 0, width 0.01)

julia> size.(s.points, 1)                           # of 100001 samples each
2-element Vector{Int64}:
 362
 401

julia> s.turns[1][1:4]                              # the start is on the section
4-element Vector{Int64}:
    0
  150
 1270
 1296

julia> s.points[1][2:3, :]                          # (x₁, p₁, x₂, p₂)
2×4 Matrix{Float64}:
 -0.0656274   0.0356066  0.12712    0.000199058
 -0.0726117  -0.0300145  0.126581  -0.00114479

julia> plot(s);                                     # with CairoMakie or PlotlyJS loaded
```
"""
struct PoincareSection
    plane::Int                         # degree of freedom j whose plane (xⱼ, pⱼ) is shown
    width::Float64                     # half-width of each slab |pₖ| ≤ width ⋅ max |pₖ|, relative
    points::Vector{Matrix{Float64}}    # points on the section, every coordinate, one per row; one matrix per orbit
    turns::Vector{Vector{Int}}         # turn number of each point
    scale::Matrix{Float64}             # largest |pₖ| on each orbit (row) for each degree of freedom k (column)
    tracked::Vector{Int}               # turns each orbit was tracked; fewer than nturns: lost
    nturns::Int                        # turns requested
    dims::Int                          # displayed dimensions, two or three
    positive::Bool                     # require xₖ > 0 in every constrained plane
end

# Preserve the original positional constructor.
PoincareSection(plane, width, points, turns, scale, tracked, nturns) =
    PoincareSection(plane, width, points, turns, scale, tracked, nturns, 2, true)

function _section_coordinates(s::PoincareSection)
    j = s.plane
    return s.dims == 2 ? (2j-1, 2j) : (2j-1, 2j, 2(3-j)-1)
end

function Base.show(io::IO, s::PoincareSection)
    print(io, "PoincareSection(plane ", s.plane, ", ", length(s.points), " orbit(s), ",
          sum(o -> size(o, 1), s.points; init=0), " point(s) on ", _section_label(s),
          ", width ", s.width, s.dims == 3 ? ", 3-D)" : ")")
end

# the degrees of freedom held on the section: every one but the plane shown
_section_dofs(N::Integer, plane::Integer) = [k for k in 1:N if k != plane]

# "p₂ = 0, x₂ > 0"; with three degrees of freedom "p₂ = p₃ = 0, x₂, x₃ > 0"
function _section_label(s::PoincareSection)
    ks = _section_dofs(size(s.scale, 2), s.plane)
    label = join(("p" * _subscript(k) for k in ks), " = ") * " = 0"
    return s.positive ? label * ", " * join(("x" * _subscript(k) for k in ks), ", ") * " > 0" : label
end

# whether the point x is on the section: |pₖ| ≤ tol[k] and optionally xₖ > 0
_on_section(x, ks, tol, positive) =
    all(abs(x[2k]) <= tol[k] && (!positive || x[2k-1] > 0) for k in ks)

function _section_dims(nv, dims)
    dims in (2, 3) || throw(ArgumentError("dims must be 2 or 3"))
    dims == 3 && nv != 4 && throw(ArgumentError("a 3-D section requires a 4-D orbit"))
    return Int(dims)
end

function _section_planes(nv, plane, width)
    (iseven(nv) && nv >= 4) || throw(ArgumentError(
        "a Poincaré section needs two or more degrees of freedom (4 or more coordinates), got $nv"))
    planes = plane isa Integer ? [Int(plane)] : collect(Int, plane)
    isempty(planes) && throw(ArgumentError("no section planes"))
    all(j -> 1 <= j <= nv ÷ 2, planes) ||
        throw(ArgumentError("plane must be between 1 and $(nv ÷ 2)"))
    0 < width < 1 || throw(ArgumentError("width must be between 0 and 1"))
    return planes
end

_point_matrix(rows, nv) = isempty(rows) ? zeros(0, nv) : permutedims(reduce(hcat, rows))

"""
    poincare_section(M, starts; nturns=100000, bound=Inf, plane=1, width=0.01,
                     dims=2, positive=true)
    poincare_section(orbits; plane=1, width=0.01, nturns=nothing, dims=2, positive=true)
    poincare_section(s::PoincareSection; dims=s.dims)

The surface of section of a map with two or more degrees of freedom: the turns
of each orbit at which every degree of freedom `k` other than `j = plane` is at
`pₖ = 0` with `xₖ > 0`, within a slab `|pₖ| ≤ width ⋅ max |pₖ|` of relative
half-width `width`, shown in the plane `(xⱼ, pⱼ)`. Each point is a sampled turn, without
interpolation. A transverse cut of a full-dimensional invariant torus gives
one or more curves. Finite width can broaden them even for regular motion.

Pass a collection such as `plane=1:3` to return a vector of sections in that
order, sharing both tracking passes. A single integer returns one section.

For a 4-D map, `dims=3` plots `(x₁, p₁, x₂)` for plane 1 and `(x₂, p₂, x₁)`
for plane 2. Pass `positive=false` to keep both signs of the constrained
coordinates. Change the view of an existing section with
`poincare_section(s; dims=3)`, which shares the original arrays. Points
are left unconnected because return times need not follow the curve.

The first form tracks the starting points `starts` (one point or a vector of
points) for `nturns` turns, stopping where an orbit leaves `bound` (by default
where it overflows). It does not store the orbits: it tracks each one twice,
first for the largest `|pₖ|` and then for the points, and so runs to millions
of turns in little memory. Use a deterministic map for replay. It gives the same points as the second form on the
orbits `orbit(M, z, nturns; bound)`. The second form takes tracked orbits (rows
are turns), cut at their first point that is not finite and at `nturns`.

For independent uniform rotation angles each narrow slab keeps roughly
`width/π` of the turns: with two
degrees of freedom and the default `width = 0.01`, a few turns in a thousand;
with three, two slabs, about one in 10⁵. Coupling and resonances can change
these fractions. With the default sign cut, a constrained plane at rest (`xₖ = pₖ = 0`) excludes every
turn because its coordinate is never positive.

# Examples

```julia-repl
julia> f = henon_map_4d(0.282, 0.6135);

julia> sections = poincare_section(f, [0.1, 0.0, 0.1, 0.0]; nturns=300_000, plane=1:2);

julia> [length(only(s.turns)) for s in sections]
2-element Vector{Int64}:
 1089
 1126

julia> poincare_section(sections[2]; dims=3)
PoincareSection(plane 2, 1 orbit(s), 1126 point(s) on p₁ = 0, x₁ > 0, width 0.01, 3-D)
```
"""
function poincare_section(M, starts; nturns::Integer=100_000, bound::Real=Inf,
                          plane::Union{Integer,_Planes}=1, width::Real=0.01,
                          dims::Integer=2, positive::Bool=true)
    nturns >= 0 || throw(ArgumentError("nturns must not be negative"))
    zs = _start_list(starts)
    isempty(zs) && throw(ArgumentError("no starting points"))
    nv = length(first(zs))
    all(z -> length(z) == nv, zs) ||
        throw(DimensionMismatch("the starting points need the same number of coordinates"))
    planes = _section_planes(nv, plane, width)
    _section_dims(nv, dims)
    all(z -> all(isfinite, z), zs) || throw(ArgumentError("the starting points must be finite"))
    N = nv ÷ 2
    ks = [_section_dofs(N, j) for j in planes]
    points = [Matrix{Float64}[] for _ in planes]
    turns = [Vector{Int}[] for _ in planes]
    scale, tracked = zeros(length(zs), N), zeros(Int, length(zs))
    for (i, z0) in enumerate(zs)
        # first pass: how long the orbit stays, and the largest |pₖ| on it
        s = [abs(z0[2k]) for k in 1:N]
        x, n = z0, 0
        while n < nturns
            x = M(x)
            (all(isfinite, x) && maximum(abs, x) <= bound) || break
            n += 1
            for k in 1:N
                s[k] = max(s[k], abs(x[2k]))
            end
        end
        # second pass: the points on the section
        tol = width .* s
        rows = [Vector{Float64}[] for _ in planes]
        ts = [Int[] for _ in planes]
        x = z0
        for t in 0:n
            t > 0 && (x = M(x))
            for j in eachindex(planes)
                _on_section(x, ks[j], tol, positive) || continue
                push!(rows[j], collect(Float64, x))
                push!(ts[j], t)
            end
        end
        for j in eachindex(planes)
            push!(points[j], _point_matrix(rows[j], nv))
            push!(turns[j], ts[j])
        end
        scale[i, :] = s
        tracked[i] = n
    end
    sections = [PoincareSection(planes[j], Float64(width), points[j], turns[j],
                               copy(scale), copy(tracked), Int(nturns), dims, positive) for j in eachindex(planes)]
    return plane isa Integer ? only(sections) : sections
end

function poincare_section(orbits; plane::Union{Integer,_Planes}=1, width::Real=0.01,
                          nturns=nothing, dims::Integer=2, positive::Bool=true)
    orbs, nv, T = _orbit_rows(orbits, nturns)
    planes = _section_planes(nv, plane, width)
    _section_dims(nv, dims)
    N = nv ÷ 2
    scale = [maximum(abs, view(o, :, 2k)) for o in orbs, k in 1:N]
    sections = map(planes) do j
        ks = _section_dofs(N, j)
        points, turns = Matrix{Float64}[], Vector{Int}[]
        for (i, o) in enumerate(orbs)
            tol = width .* view(scale, i, :)
            keep = [r for r in axes(o, 1) if _on_section(view(o, r, :), ks, tol, positive)]
            push!(points, o[keep, :])
            push!(turns, keep .- 1)
        end
        PoincareSection(j, Float64(width), points, turns, copy(scale),
                        [size(o, 1) - 1 for o in orbs], T, dims, positive)
    end
    return plane isa Integer ? only(sections) : sections
end

function poincare_section(s::PoincareSection; dims::Integer=s.dims)
    _section_dims(2size(s.scale, 2), dims)
    return PoincareSection(s.plane, s.width, s.points, s.turns, s.scale, s.tracked,
                           s.nturns, dims, s.positive)
end
