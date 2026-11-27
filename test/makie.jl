# The Makie extension: every result converts to a figure layout. No backend is
# needed to build the figures; nothing is rendered here.
using Makie

@testset "Makie extension" begin
    results = (PLOT_SCAN, PLOT_SCANS4[1], PLOT_PP, PLOT_TD, PLOT_AA,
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
end
