# The Makie extension: every result converts to a figure layout. No backend is
# needed to build the figures; nothing is rendered here.
using Makie

@testset "Makie extension" begin
    results = (PLOT_SCAN, PLOT_SCANS4[1], PLOT_PP, PLOT_TD, PLOT_WPD, PLOT_WPD1, PLOT_AA,
               phase_portrait(PLOT_KA, PLOT_ORBITS))
    for x in results
        spec = Makie.convert_arguments(Makie.Plot{Makie.plot}, x)
        @test spec isa Makie.GridLayoutSpec
        fap = plot(x)
        axes = filter(c -> c isa Axis, fap.figure.content)
        @test !isempty(axes)
        @test any(c -> c isa Legend, fap.figure.content)
        @test all(ax -> !isempty(ax.scene.plots), axes)
        # into a position of an existing figure
        fig = Figure()
        plot(fig[1, 2], x)
        @test count(c -> c isa Axis, fig.content) == length(axes)
        # one panel into an existing axis
        ax = Axis(Figure()[1, 1])
        plot!(ax, x)
        @test !isempty(ax.scene.plots) && !isempty(ax.xlabel[])
    end
    # amplitude scan: a tune row and a fluctuation row per degree of freedom
    fap = plot(PLOT_SCANS4[1])
    axes = filter(c -> c isa Axis, fap.figure.content)
    @test length(axes) == 4
    @test count(ax -> ax.yscale[] === log10, axes) == 2
    @test Set(ax.ylabel[] for ax in axes) == Set(["ν₁", "ν₂", "invariant fluctuation"])
    ax = Axis(Figure()[1, 1])
    plot!(ax, PLOT_SCANS4[1]; panel=(2, 2))
    @test ax.ylabel[] == "invariant fluctuation" && ax.yscale[] === log10
    # the x label of the top row is kept but hidden in the grid
    @test count(ax -> ax.xlabelvisible[], axes) == 2
    # a scan whose particles are all lost still draws (log axis without data)
    lost = amplitude_scan(PLOT_KA, [2.0, 3.0]; map=PLOT_F, nturns=64)
    @test all(isnan, lost.fluctuation_koopman)
    @test plot(lost).figure isa Figure
    # the eigenfunction angle comes with a colour bar
    @test any(c -> c isa Colorbar, plot(PLOT_PP).figure.content)
    @test !any(c -> c isa Colorbar, plot(phase_portrait(PLOT_KA, PLOT_ORBITS)).figure.content)
    # working-point diagram: the whole window and the zoom, sharing a distance colour bar
    content = plot(PLOT_WPD).figure.content
    axes = filter(c -> c isa Axis, content)
    @test length(axes) == 2 && count(c -> c isa Colorbar, content) == 1
    @test [ax.title[] for ax in axes] == ["resonances up to order 6", "around the working point"]
    legend = only(filter(c -> c isa Legend, content))
    labels = [e.label[] for g in legend.entrygroups[] for e in g[2]]
    @test labels[1:2] == ["working point", "3ν₁ − 2ν₂ = 0, Δ = 0.01"] && labels[end] == "order 6"
    ax = Axis(Figure()[1, 1])
    plot!(ax, PLOT_WPD; panel=2)
    @test ax.ylabel[] == "ν₂"
    # one degree of freedom: the distance profile, no colour bar
    content = plot(PLOT_WPD1).figure.content
    @test count(c -> c isa Axis, content) == 1 && !any(c -> c isa Colorbar, content)
    @test only(filter(c -> c isa Axis, content)).ylabel[] == "Δ to the nearest resonance"
    # orbit view: an Axis3 per orbit, one colour bar, no legend
    content = plot(PLOT_OV).figure.content
    axes3 = filter(c -> c isa Axis3, content)
    @test length(axes3) == 2 && count(c -> c isa Colorbar, content) == 1
    @test !any(c -> c isa Legend || c isa Axis, content)
    @test [(ax.xlabel[], ax.ylabel[], ax.zlabel[]) for ax in axes3] == fill(("x₁", "p₁", "x₂"), 2)
    @test [ax.title[] for ax in axes3] == [Konda._orbit_title(PLOT_OV, i) for i in 1:2]
    @test only(filter(c -> c isa Colorbar, content)).label[] == "p₂"
    @test all(ax -> !isempty(ax.scene.plots), axes3)
    fig = Figure()
    plot(fig[1, 2], PLOT_OV)
    @test count(c -> c isa Axis3, fig.content) == 2
    ax = Axis3(Figure()[1, 1])
    plot!(ax, PLOT_OV; panel=2)
    @test (ax.xlabel[], ax.zlabel[]) == ("x₁", "x₂") && !isempty(ax.scene.plots)
    @test_throws ArgumentError plot!(Axis(Figure()[1, 1]), PLOT_OV)
    # Poincaré section: one axis, the section in the title
    content = plot(PLOT_PS).figure.content
    ax = only(filter(c -> c isa Axis, content))
    @test (ax.xlabel[], ax.ylabel[], ax.title[]) == ("x₁", "p₁", "section p₂ = 0, x₂ > 0")
    @test !isempty(ax.scene.plots)
    ax = Axis(Figure()[1, 1])
    plot!(ax, PLOT_PS)
    @test ax.ylabel[] == "p₁" && !isempty(ax.scene.plots)
    ax3 = only(filter(c -> c isa Axis3, plot(PLOT_PS3).figure.content))
    @test (ax3.xlabel[], ax3.ylabel[], ax3.zlabel[]) == ("x₂", "p₂", "x₁")
    @test ax3.title[] == "section p₁ = 0"
    ax3 = Axis3(Figure()[1, 1])
    plot!(ax3, PLOT_PS3)
    @test ax3.zlabel[] == "x₁" && !isempty(ax3.scene.plots)
    @test_throws ArgumentError plot!(ax3, PLOT_PS)
    @test_throws ArgumentError plot!(ax, PLOT_PS3)
end
