# The PlotlyBase extension: every result becomes a Plot that serialises to
# valid JSON (no NaN; lost points are written as null).
using PlotlyBase

@testset "PlotlyBase extension" begin
    results = (PLOT_SCAN, PLOT_SCANS4[1], PLOT_PP, PLOT_TD, PLOT_AA,
               phase_portrait(PLOT_KA, PLOT_ORBITS))
    for x in results
        p = PlotlyBase.Plot(x)
        @test p isa PlotlyBase.Plot
        @test !isempty(p.data)
        json = sprint(print, p)
        @test occursin("\"data\"", json) && !occursin("NaN", json)
    end
    # amplitude scan: four panels with linked x axes, log scale for the fluctuation
    p = PlotlyBase.Plot(PLOT_SCANS4[1])
    @test p.layout[:yaxis3][:type] == "log" && p.layout[:yaxis][:type] == "linear"
    @test p.layout[:xaxis4][:matches] == "x"
    @test p.layout[:yaxis2][:title][:text] == "ν₂"
    # the lost point of the 1-D scan is a gap
    @test any(t -> t[:mode] == "markers" && t[:y][end] === nothing, PlotlyBase.Plot(PLOT_SCAN).data)
    # every level in one contour trace (plus its halo over the angle), drawn at
    # the levels themselves
    p = PlotlyBase.Plot(PLOT_PP)
    @test count(t -> t[:type] == "contour", p.data) == 2
    @test count(t -> t[:type] == "heatmap", p.data) == 1
    @test count(t -> t[:type] == "contour", PlotlyBase.Plot(phase_portrait(PLOT_KA, PLOT_ORBITS)).data) == 1
    # orientation: row k of z is p[k], column i is x[i] (PlotlyBase would transpose otherwise)
    hm = only(t for t in p.data if t[:type] == "heatmap")
    @test hm[:transpose] == false
    @test hm[:z][5][9] ≈ PLOT_PP.angle[9, 5] rtol = 1e-5
    @test hm[:x][9] == PLOT_PP.x[9] && hm[:y][5] == PLOT_PP.p[5]
    @test all(t[:transpose] == false for t in p.data if t[:type] == "contour")
    ext = Base.get_extension(Konda, :KondaPlotlyBaseExt)
    lv = [0.1, 0.2, 0.5]
    @test ext._level_index([0.1 0.2; 0.35 0.5], lv) ≈ [1 2; 2.5 3]
    @test ext._level_index(reshape([0.0, 0.7], 1, 2), lv) ≈ [0.0 3 + 2 / 3]
    # resonance lines: one trace per order; equal scales
    p = PlotlyBase.Plot(PLOT_TD)
    @test count(t -> startswith(string(t[:name]), "order"), p.data) ==
          length(unique(l.order for l in PLOT_TD.lines))
    @test p.layout[:yaxis][:scaleanchor] == "x"
    # layout keywords pass through
    @test PlotlyBase.Plot(PLOT_AA; title="orbit").layout[:title] == "orbit"
end
