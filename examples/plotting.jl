# Plotting Konda results with Makie or Plotly.
#
#   julia --project=examples examples/plotting.jl [outdir]                                 # PNG
#     (examples/Project.toml has Konda and CairoMakie; or any env with both)
#   julia --project=<env with Konda and PlotlyBase> examples/plotting.jl plotly [outdir]   # HTML
#
# Every result below is a plain container of arrays, computed without any
# plotting package. Loading Makie or PlotlyBase (PlotlyJS loads it too) makes
# `plot(x)` / `Plot(x)` draw it as a complete figure.

using Konda

engine = !isempty(ARGS) && ARGS[1] == "plotly" ? :plotly : :makie
outdir = mkpath(get(ARGS, engine === :plotly ? 2 : 1, joinpath(tempdir(), "konda_figures")))

if engine === :makie
    using CairoMakie
    function save_figure(name, x; kwargs...)
        file = joinpath(outdir, name * ".png")
        save(file, plot(x; kwargs...))
        println(file)
    end
else
    using PlotlyBase      # with PlotlyJS: `plot(x)` opens it, `savefig(plot(x), "x.png")`
    function save_figure(name, x; kwargs...)
        file = joinpath(outdir, name * ".html")
        open(io -> PlotlyBase.to_html(io, Plot(x)), file, "w")
        println(file)
    end
end

# --- one degree of freedom: the Hénon map --------------------------------------

f = henon_map(0.215)
m = TaylorMap(f, 2, 9)
ka = koopman_analysis(m)
nf = normal_form(m)

# tunes (Koopman, normal form, NAFF on tracking) and invariant quality
scan = amplitude_scan(ka, 0.01:0.01:0.6; map=f, normal_form=nf)
save_figure("henon_amplitude_scan", scan; figure=(size=(650, 600),))

# tracked orbits on the contours of the Koopman action |w|²/2 …
orbits = [orbit(f, [a, 0.0], 1000) for a in 0.05:0.05:0.6]
save_figure("henon_phase_portrait", phase_portrait(ka, orbits); figure=(size=(600, 600),))

# … and over the angle arg w of the eigenfunction
save_figure("henon_eigenfunction", phase_portrait(ka, orbits[1:6]; angle=true);
            figure=(size=(650, 600),))

# action against angle along one orbit: flat for an exact invariant
save_figure("henon_action_angle", action_angle(ka, orbits[4]; normal_form=nf))

# the tune among the resonances an order-9 analysis meets (orders up to 10)
save_figure("henon_working_point", working_point_diagram(ka; max_order=10);
            figure=(size=(700, 380),))

# --- two degrees of freedom: the 4-D Hénon map -----------------------------------

F = henon_map_4d(0.21, 0.31)
ka4 = koopman_analysis(TaylorMap(F, 4, 7))

# scans along x₁, x₂ and the diagonal; a small component in the other plane
# gives that plane a tune, so that the scans also show the cross-detuning
directions = ([1, 0, 0.01, 0], [0.01, 0, 1, 0], [1, 0, 1, 0] ./ sqrt(2))
scans = [amplitude_scan(ka4, 0:0.01:0.2; map=F, direction=d) for d in directions]
save_figure("henon4d_amplitude_scan", scans[1]; figure=(size=(900, 600),))
save_figure("henon4d_tune_diagram",
            tune_diagram(ka4; footprint=scans, methods=(:koopman, :tracking), max_order=5);
            figure=(size=(700, 550),))

# how far the working point is from the resonances (orders up to 8 for the
# order-7 analysis), over the half cell and in a zoom on the working point
save_figure("henon4d_working_point", working_point_diagram(ka4; max_order=8);
            figure=(size=(850, 560),))

# frequency map analysis: the change of the NAFF tunes between the two halves
# of each orbit, over a grid of starting points (x₁, 0, x₂, 0) and in the tune
# plane with the resonance lines; the regular core is dark
G = henon_map_4d(0.282, 0.6135)
fm = frequency_map(G, [[x, 0.0, y, 0.0] for x in -0.45:0.02:0.45, y in 0.01:0.02:0.65];
                   nturns=1024, bound=5.0, survival=5000)
save_figure("henon4d_frequency_map", fm; figure=(size=(800, 520),))

# orbits in the coordinates (x₁, p₁, x₂), coloured by p₂, with their tunes: a
# torus, a thinner torus locked to the resonance ν₁ − 2ν₂ = 1, and an orbit
# that leaves |z| ≤ 1
starts = [[0.1, 0.0, 0.1, 0.0], [0.037, 0.0, 0.19, 0.0], [0.4, 0.0, 0.4, 0.0]]
save_figure("henon4d_orbits", orbit_view(G, starts; bound=1.0); figure=(size=(1300, 520),))

# the surface of section p₂ = 0, x₂ > 0: a closed curve for each regular orbit,
# a band for a chaotic one that survives
save_figure("henon4d_section",
            poincare_section(G, [starts[1], starts[2], [0.35, 0.0, 0.2, 0.0]]; nturns=200_000,
                             bound=1.0);
            figure=(size=(600, 520),))
