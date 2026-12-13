# The PlotlyBase extension: every result becomes a Plot that serialises to
# valid JSON (no NaN; lost points are written as null).
using PlotlyBase

@testset "PlotlyBase extension" begin
    results = (PLOT_SCAN, PLOT_SCANS4[1], PLOT_PP, PLOT_TD, PLOT_WPD, PLOT_WPD1, PLOT_AA,
               phase_portrait(PLOT_KA, PLOT_ORBITS), PLOT_OV, PLOT_PS, PLOT_PS3)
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
    @test any(t -> "3ν₁ − 2ν₂ = 0" in t[:text], filter(t -> haskey(t, :text), p.data))
    # working-point diagram: two equal-scale panels, one colour scale, the zoom outlined
    p = PlotlyBase.Plot(PLOT_WPD)
    hms = filter(t -> t[:type] == "heatmap", p.data)
    @test length(hms) == 2 && [t[:showscale] for t in hms] == [false, true]
    @test hms[1][:zmax] == hms[2][:zmax] == maximum(PLOT_WPD.windows[1].distance)
    @test hms[2][:z][3][5] ≈ PLOT_WPD.windows[2].distance[5, 3] rtol = 1e-5
    @test p.layout[:yaxis2][:scaleanchor] == "x2"
    rect = only(p.layout[:shapes])
    @test (rect[:x0], rect[:x1]) == PLOT_WPD.windows[2].xlims
    names = [string(t[:name]) for t in p.data if haskey(t, :name)]
    @test "1: 3ν₁ − 2ν₂ = 0, Δ = 0.01" in names
    @test count(t -> get(t, :name, "") == "working point" && t[:showlegend], p.data) == 1
    p = PlotlyBase.Plot(PLOT_WPD1)
    @test any(t -> get(t, :fill, "") == "tozeroy", p.data)
    @test "1: 5ν₁ = 1, Δ = 0.075" in [string(t[:name]) for t in p.data if haskey(t, :name)]
    # orbit view: a 3-D scene per orbit, one colour scale
    p = PlotlyBase.Plot(PLOT_OV)
    tr = filter(t -> t[:type] == "scatter3d", p.data)
    @test length(tr) == 2 && [t[:scene] for t in tr] == ["scene", "scene2"]
    @test [t[:marker][:showscale] for t in tr] == [false, true]
    o = PLOT_OV.orbits[2]
    @test (tr[2][:x], tr[2][:y], tr[2][:z]) == (o[:, 1], o[:, 2], o[:, 3])
    @test tr[2][:marker][:color] == o[:, 4] && tr[2][:customdata][end] == [o[end, 4], size(o, 1) - 1]
    @test all((t[:marker][:cmin], t[:marker][:cmax]) == PLOT_OV.colorrange for t in tr)
    @test p.layout[:scene2][:aspectmode] == "cube" && p.layout[:scene][:zaxis][:title][:text] == "x₂"
    @test [a[:text] for a in p.layout[:annotations]] ==
          [replace(Konda._orbit_title(PLOT_OV, i), "\n" => "<br>") for i in 1:2]
    # Poincaré section: every point, with its orbit and turn
    p = PlotlyBase.Plot(PLOT_PS)
    t = only(p.data)
    @test t[:x] == reduce(vcat, PLOT_PS.points)[:, 1] && t[:y] == reduce(vcat, PLOT_PS.points)[:, 2]
    @test t[:customdata][1] == [1, 0] && t[:customdata][end] == [2, PLOT_PS.turns[2][end]]
    @test p.layout[:title][:text] == "section p₂ = 0, x₂ > 0"
    p = PlotlyBase.Plot(PLOT_PS3)
    t = only(p.data)
    pts = only(PLOT_PS3.points)
    @test t[:type] == "scatter3d" && t[:mode] == "markers"
    @test (t[:x], t[:y], t[:z]) == (pts[:, 3], pts[:, 4], pts[:, 1])
    @test p.layout[:scene][:zaxis][:title][:text] == "x₁"
    @test last(t[:customdata]) == [1, last(only(PLOT_PS3.turns))]
    # layout keywords pass through
    @test PlotlyBase.Plot(PLOT_AA; title="orbit").layout[:title] == "orbit"
end
