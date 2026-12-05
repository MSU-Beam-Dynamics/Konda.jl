# Plotting

Four functions turn an analysis into a plot-ready result. They need no
plotting package; their fields are plain arrays, so the results can also be
plotted with any other engine.

| Function | Result | Figure |
|---|---|---|
| [`amplitude_scan`](@ref) | [`AmplitudeScan`](@ref) | tunes from the Koopman analysis, the normal form and tracking, and the invariant fluctuation, against the starting amplitude |
| [`phase_portrait`](@ref) | [`PhasePortrait`](@ref) | tracked orbits on the contours of an invariant, optionally over the angle of the eigenfunction |
| [`tune_diagram`](@ref) | [`TuneDiagram`](@ref) | resonance lines, the working point and tune footprints |
| [`action_angle`](@ref) | [`ActionAngle`](@ref) | the relative deviation of each action from its mean against its angle along one orbit |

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
