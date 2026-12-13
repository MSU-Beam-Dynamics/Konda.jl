# Plotting

Eight functions turn an analysis or tracking into a plot-ready result. They need no
plotting package; their fields are plain arrays, so the results can also be
plotted with any other engine.

| Function | Result | Figure |
|:---|:---|:---|
| [`amplitude_scan`](@ref) | [`AmplitudeScan`](@ref) | tunes from the Koopman analysis, the normal form and tracking, and the invariant fluctuation, against the starting amplitude |
| [`phase_portrait`](@ref) | [`PhasePortrait`](@ref) | tracked orbits on the contours of an invariant, optionally over the angle of the eigenfunction |
| [`tune_diagram`](@ref) | [`TuneDiagram`](@ref) | resonance lines, the working point and tune footprints |
| [`working_point_diagram`](@ref) | [`WorkingPointDiagram`](@ref) | the distance from the nearest resonance over the tune plane, with the working point and its nearest resonances |
| [`action_angle`](@ref) | [`ActionAngle`](@ref) | the relative deviation of each action from its mean against its angle along one orbit |
| [`frequency_map`](@ref) | [`FrequencyMap`](@ref) | the tune change between the two halves of tracked orbits, over the starting points and in the tune plane with the resonance lines |
| [`orbit_view`](@ref) | [`OrbitView`](@ref) | orbits of a map with two or more degrees of freedom in three coordinates, with a fourth as colour, and the tunes of each |
| [`poincare_section`](@ref) | [`PoincareSection`](@ref) | the turns of orbits at which the other degrees of freedom are at ``p_k = 0``, ``x_k > 0``, in the plane of one degree of freedom |

Loading [Makie](https://docs.makie.org) (any backend) or
[PlotlyBase](https://github.com/sglyon/PlotlyBase.jl) /
[PlotlyJS](https://github.com/JuliaPlots/PlotlyJS.jl) makes `plot` draw them as
complete figures, with labelled axes and a legend. Both engines draw the same
panels in the same colours: tracking in black, the linear reference in gray,
Koopman in blue and the normal form in dashed orange.

```@setup plotting
using CairoMakie
CairoMakie.activate!(type = "png", px_per_unit = 1.5)
```

```@example plotting
using Konda, CairoMakie

f  = henon_map(0.215)
m  = TaylorMap(f, 2, 9)
ka = koopman_analysis(m)
nf = normal_form(m)
nothing # hide
```

## Amplitude scans

`amplitude_scan(ka, amplitudes; map, normal_form)` tracks the starting points
`a * direction` with `map` and compares the tunes and invariants of the
analysis with tracking. Pass the exact map: the default, the Taylor map of the
analysis itself, is only as good as the truncation.

```@example plotting
scan = amplitude_scan(ka, 0.01:0.01:0.45; map = f, normal_form = nf)
plot(scan; figure = (size = (650, 560),))
```

Keywords: `direction` (default: the `x` of degree of freedom `plane`),
`nturns` (tracking length, default 1024) and `navg` (turns the Koopman and
normal-form tunes average over, default 64). A degree of freedom with no
amplitude has no tune: to see the cross-detuning ``\nu_2(x_1)``, give the
direction a small component in the other plane, for example
`direction = [1, 0, 0.01, 0]`.

## Phase portraits

`phase_portrait(ka, orbits)` contours the Koopman action ``|w_j|^2/2`` through
the starting point of each orbit; `angle = true` adds the angle ``\arg w_j``
behind the contours. Any other observable can be contoured with
`phase_portrait(f, orbits; label)`, for example a model invariant or
[`approximate_invariant`](@ref).

```@example plotting
orbits = [orbit(f, [a, 0.0], 1000) for a in 0.05:0.05:0.3]
plot(phase_portrait(ka, orbits; angle = true); figure = (size = (600, 520),))
```

## Tune diagrams

`tune_diagram(x; footprint, max_order)` draws the resonance lines up to
`max_order` around the working point of a map with two degrees of freedom,
with optional footprints from amplitude scans:

```@example plotting
F = henon_map_4d(0.21, 0.31)
ka4 = koopman_analysis(TaylorMap(F, 4, 7))
directions = ([1, 0, 0.01, 0], [0.01, 0, 1, 0], [1, 0, 1, 0] ./ sqrt(2))
scans = [amplitude_scan(ka4, 0:0.01:0.2; map = F, direction = d) for d in directions]
plot(tune_diagram(ka4; footprint = scans, methods = (:koopman, :tracking), max_order = 5);
     figure = (size = (650, 520),))
```

The window defaults to the working point and the footprints with a margin of
0.02; widen it with `xlims` and `ylims` to see more resonances.

## Choosing a working point

`working_point_diagram(x; max_order)` shows how far the working point is from
the resonances and where the tune plane has more room. The distance from the
resonance ``\mathbf n\cdot\boldsymbol\nu = k`` is
``\Delta = |\mathbf n\cdot\boldsymbol\nu - k|``, the measure of
[`resonance_table`](@ref) and the quantity in the small denominators
``|\lambda^\alpha - \lambda_j| = 2\sin(\pi\Delta)`` of the analysis. The diagram
shades every tune by ``\Delta`` of its nearest resonance, white on a resonance
and green far from all of them, over the half cell ``(0, 1/2)^2`` and over a
zoom on the working point, where dashed lines join the working point to its
nearest resonances, numbered as in the legend. An analysis of order ``N`` meets
the resonances up to order ``N + 1``, so for the order-7 analysis above:

```@example plotting
wpd = working_point_diagram(ka4; max_order = 8)
plot(wpd; figure = (size = (850, 560),))
```

The working point is 0.01 from ``3\nu_1 - 2\nu_2 = 0``, and that sets the
smallest denominator of the analysis:

```@example plotting
2sin(π * wpd.nearest[1].distance), ka4.modes[1].min_denominator
```

The zoom shows a darker pocket just below and to the right of the working
point. A working point there is almost twice as far from every resonance, and
the denominators of its analysis grow in proportion:

```@example plotting
t = [0.2115, 0.3077]
working_point_diagram(t; max_order = 8).nearest[1]
```

```@example plotting
koopman_analysis(TaylorMap(henon_map_4d(t...), 4, 7)).modes[1].min_denominator
```

A resonance counts only if the map drives it. The 4-D Hénon map is symmetric
under ``(x_2, p_2) \to -(x_2, p_2)``, so resonances with odd ``n_2`` leave no
denominator. The diagram shows every resonance; [`driving_terms`](@ref), or the
analysis of a candidate as above, tells which of them matter.

With one degree of freedom the diagram is the tune axis, with the distance
profile over it. The Hénon tune 0.215 is 0.065 from ``9\nu_1 = 2``, the
resonance behind the smallest denominator of the order-9 analysis, and 0.075
from ``5\nu_1 = 1``:

```@example plotting
plot(working_point_diagram(ka; max_order = 10); figure = (size = (700, 380),))
```

`zoom` sets the half-width of the zoom (`zoom = false` leaves it out), `nearest`
the number of resonances marked, and `xlims`, `ylims` the window.

## [Frequency maps](@id plotting-frequency-maps)

`frequency_map(M, points; nturns)` tracks each starting point and records the
change of the NAFF tunes between the first and the second half of its orbit
(see [Tracking, NAFF and EDMD](@ref)). For a grid of starting points the plot
shows ``\log_{10}|\Delta\boldsymbol\nu|`` over the grid, and next to it the tunes
of the first half, coloured the same way, among the resonance lines up to
`max_order`:

```@example plotting
G = henon_map_4d(0.282, 0.6135)
fm = frequency_map(G, [[x, 0.0, y, 0.0] for x in -0.45:0.03:0.45, y in 0.02:0.03:0.62];
                   nturns = 1024, bound = 5.0, survival = 2000)
plot(fm; figure = (size = (750, 500),))
```

The regular core near the origin is dark: the tunes of its orbits agree to
about ``10^{-10}``. The change grows outwards, to ``10^{-3}`` and more in the
chaotic layer at the edge of the stable region. In the tune plane the orbits
trapped in the resonance ``\nu_1 - 2\nu_2 = 1`` lie along its line, their
tunes locked to it. The points need not form a grid: for a vector of points
only the tune plane is drawn, and for one degree of freedom the tune against
the starting coordinate that varies most.

## Orbits in three dimensions

`orbit_view(M, starts; nturns, bound)` tracks each starting point and shows its
orbit in three phase-space coordinates, by default ``(x_1, p_1, x_2)``, with a
fourth, ``p_2``, as colour, each orbit in its own 3-D axis. The title of each
panel gives the tunes of the orbit and its diffusion
``\log_{10}|\Delta\boldsymbol\nu|``, from NAFF on the two halves of the orbit
as in the frequency map:

```@example plotting
starts = [[0.1, 0.0, 0.1, 0.0], [0.037, 0.0, 0.19, 0.0], [0.4, 0.0, 0.4, 0.0]]
v = orbit_view(G, starts; bound = 1.0)
plot(v; figure = (size = (1300, 520),))
```

The first orbit fills a torus. The second fills a thinner tube that winds
around a periodic orbit of the resonance ``\nu_1 - 2\nu_2 = 1``, seen in the
frequency map above; its tunes are locked to the resonance,

```@example plotting
v.tunes[2, 1] - 2v.tunes[2, 2]
```

and still regular, with a diffusion of ``10^{-10}``. The third leaves the bound
after a few dozen turns. Without a `bound` a lost orbit is drawn up to its
overflow, and its last turns then fill its panel. `coordinates` and `color`
choose other coordinates, for example `coordinates = (1, 3, 4), color = 2`;
`orbit_view(orbits)` takes orbits already tracked. With PlotlyJS each scene
can be rotated with the mouse, and hover gives the four coordinates and the
turn.

## Poincaré sections

`poincare_section(M, starts; nturns, plane)` keeps the turns at which every
other degree of freedom ``k`` is at ``p_k = 0`` with ``x_k > 0``, within a slab
``|p_k| \le w \max|p_k|`` of relative half-width ``w`` = `width` (0.01 by
default), and shows them in the plane ``(x_j, p_j)`` of degree of freedom
``j`` = `plane`. The map is sampled at integer turns. A transverse
cut of a full-dimensional invariant torus gives one or more curves. A finite
slab thickens these curves, so a band of points alone does not establish chaos.
Pass `plane=1:2` to get both sections as a vector in one pair of tracking passes.
The two orbits above, and a chaotic one that survives:

```@example plotting
s = poincare_section(G, [starts[1], starts[2], [0.35, 0.0, 0.2, 0.0]]; nturns = 200_000, bound = 1.0)
plot(s; figure = (size = (600, 520),))
```

The torus gives the large closed curve. The orbit locked to the resonance gives
the small loop: it circles the point where the resonant periodic orbit crosses
the section. The chaotic orbit, with a diffusion of about ``10^{-3}``, fills a
band around both. The orbits are not stored, so tracking runs to millions of
turns in little memory; with three degrees of freedom there are two slabs.
For independent circular rotations with uniform phases, the fraction kept is
``(\arcsin(w)/\pi)^2``, about one turn in ``10^5`` at the default width.
Resonance locking and coupling can change the sampling density. Check a
feature by narrowing the slabs and increasing the tracking duration. On the
integrable 4-D McMillan map the error in the section falls in proportion to ``w``.

### Seeing the third coordinate

For a 4-D map, `dims=3` keeps the other position as the third axis. In
plane 2 the axes are ``(x_2,p_2,x_1)``. Here we keep both signs of ``x_1``
to see how branches that cross in projection separate in space.

```@example plotting
cut = poincare_section(G, [0.24, 0.0, 0.30, 0.0]; nturns=300_000,
                       plane=2, dims=3, positive=false)
plot(cut; figure=(size=(640, 500),))
```

Rotate `PlotlyBase.Plot(cut)` in an interactive viewer and hover for the
orbit and turn. Use `poincare_section(cut; dims=2)` to project the same
points without tracking again. The samples trace curves on a regular torus.
Joining consecutive returns would draw chords across them.

## Action against angle

`action_angle(ka, orbit; normal_form)` shows how far each action is from
constant along one orbit. `linear = false` leaves out the linear action, which
varies far more than the nonlinear ones:

```@example plotting
plot(action_angle(ka, orbit(f, [0.2, 0.0], 500); normal_form = nf, linear = false))
```

## Composing figures

With Makie a result can fill one cell of a larger figure, and a single panel
can be drawn into an existing axis:

```@example plotting
fig = Figure(size = (1000, 420))
plot(fig[1, 1], phase_portrait(ka, orbits))
ax = Axis(fig[1, 2])
plot!(ax, scan; panel = (1, 1))           # row 1 (tunes), column 1 of the scan
fig
```

An [`OrbitView`](@ref) is drawn in 3-D axes: `plot!(Axis3(fig[1, 1]), v; panel = 2)`
draws its second orbit.

With Plotly, `Plot(x; layout...)` from PlotlyBase, or `plot(x)` from PlotlyJS,
returns an interactive figure that shows values on hover. Keyword arguments set
layout attributes:

```julia
using Konda, PlotlyJS
plot(scan; title = "Hénon map")
```

When Makie and PlotlyJS are loaded in the same session their `plot` functions
clash; write `Makie.plot(scan)` or `PlotlyBase.Plot(scan)`.
[`examples/plotting.jl`](https://github.com/MSU-Beam-Dynamics/Konda.jl/blob/main/examples/plotting.jl)
draws every figure with either engine.
