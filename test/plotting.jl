# Plot-ready results (src/plotdata.jl), then their rendering by the Makie and
# PlotlyBase extensions when those packages are available.

# fixtures, shared with the extension tests
const PLOT_F = henon_map(0.215)
const PLOT_KA = koopman_analysis(TaylorMap(PLOT_F, 2, 9))
const PLOT_NF = normal_form(TaylorMap(PLOT_F, 2, 9))
const PLOT_SCAN = amplitude_scan(PLOT_KA, [0.0, 0.05, 0.1, 0.2, 0.3, 2.0]; map=PLOT_F,
                                 normal_form=PLOT_NF, nturns=512)
const PLOT_ORBITS = [orbit(PLOT_F, [a, 0.0], 500) for a in (0.1, 0.2, 0.3)]
const PLOT_PP = phase_portrait(PLOT_KA, PLOT_ORBITS; angle=true, n=61)
const PLOT_AA = action_angle(PLOT_KA, PLOT_ORBITS[2]; normal_form=PLOT_NF)
const PLOT_F4 = henon_map_4d(0.21, 0.31)
const PLOT_KA4 = koopman_analysis(TaylorMap(PLOT_F4, 4, 5))
const PLOT_SCANS4 = [amplitude_scan(PLOT_KA4, 0:0.04:0.12; map=PLOT_F4, direction=d, nturns=256)
                     for d in ([1, 0, 0.01, 0], [0.01, 0, 1, 0])]
const PLOT_TD = tune_diagram(PLOT_KA4; footprint=PLOT_SCANS4, methods=(:koopman, :tracking))

@testset "plot data" begin
    s = PLOT_SCAN
    @test size(s.koopman) == (6, 1) && size(s.points) == (6, 2)
    @test s.points[3, :] == [0.1, 0.0]
    # the fixed point gets the linear tune, small amplitudes agree with tracking
    @test s.koopman[1, 1] == s.tracking[1, 1] == s.normal_form[1, 1] == 0.215
    @test all(abs(s.koopman[i, 1] - s.tracking[i, 1]) < 1e-7 for i in 2:4)
    @test all(abs(s.normal_form[i, 1] - s.tracking[i, 1]) < 1e-7 for i in 2:4)
    @test all(s.fluctuation_koopman[i, 1] < 1e-3 * s.fluctuation_linear[i, 1] for i in 2:4)
    # an orbit that escapes is reported as lost
    @test isnan(s.tracking[6, 1]) && isnan(s.fluctuation_koopman[6, 1])
    @test all(isnan, amplitude_scan(PLOT_KA, [0.1]; map=PLOT_F, nturns=64).normal_form)
    @test_throws ArgumentError amplitude_scan(PLOT_KA, [0.1]; plane=2)
    @test_throws ArgumentError amplitude_scan(PLOT_KA, [0.1]; nturns=8)
    @test occursin("x₁", sprint(show, s))

    # a plane at rest has no tune; a small offset gives it one
    sx = amplitude_scan(PLOT_KA4, [0.1]; map=PLOT_F4, nturns=128)
    @test isfinite(sx.koopman[1, 1]) && isnan(sx.koopman[1, 2]) && isnan(sx.tracking[1, 2])
    s4 = PLOT_SCANS4[1]
    @test all(isfinite, s4.koopman) && all(isfinite, s4.tracking)
    @test maximum(abs, s4.koopman - s4.tracking) < 5e-5      # order 5, 256 turns of NAFF

    pp = PLOT_PP
    @test length(pp.x) == length(pp.p) == 61 && size(pp.values) == (61, 61) == size(pp.angle)
    J = invariant(PLOT_KA, 1)
    @test pp.values[7, 11] ≈ J([pp.x[7], pp.p[11]])
    @test pp.angle[7, 11] ≈ angle(eigenfunction(PLOT_KA, 1)([pp.x[7], pp.p[11]]))
    @test pp.levels ≈ sort([J(o[1, :]) for o in PLOT_ORBITS])
    @test length(pp.orbits) == 3 && size(pp.orbits[1]) == (501, 2)
    @test minimum(pp.x) < minimum(o -> minimum(o[:, 1]), pp.orbits)
    @test isempty(phase_portrait(PLOT_KA, PLOT_ORBITS).angle)
    @test phase_portrait(PLOT_KA, PLOT_ORBITS; label="|w|²/2", n=11).label == "|w|²/2"
    # any observable, with explicit limits and a number of levels
    pm = phase_portrait(mcmillan_invariant(1.6, 1.0); nv=2, xlims=(-1, 1), plims=(-1, 1),
                        levels=5, n=21)
    @test length(pm.levels) == 5 && isempty(pm.orbits) && pm.x[1] == -1
    @test phase_portrait(approximate_invariant(PLOT_KA, 1); xlims=(-1, 1), plims=(-1, 1),
                         levels=[0.01, 0.02]).levels == [0.01, 0.02]
    @test_throws ArgumentError phase_portrait(mcmillan_invariant(1.6, 1.0))
    @test_throws ArgumentError phase_portrait(PLOT_KA)
    # lost points are dropped
    lost = vcat(PLOT_ORBITS[1][1:10, :], fill(NaN, 3, 2))
    @test size(phase_portrait(PLOT_KA, lost).orbits[1], 1) == 10

    td = PLOT_TD
    @test td.tunes ≈ [0.21, 0.31]
    @test length(td.footprints) == 4
    @test td.xlims[1] < 0.21 < td.xlims[2] && td.ylims[1] < 0.31 < td.ylims[2]
    for l in td.lines
        @test 1 <= l.order <= td.max_order == 5
        @test all(abs(l.n[1] * l.x[i] + l.n[2] * l.y[i] - l.k) < 1e-12 for i in 1:2)
        @test all(td.xlims[1] - 1e-12 <= x <= td.xlims[2] + 1e-12 for x in l.x)
        @test all(td.ylims[1] - 1e-12 <= y <= td.ylims[2] + 1e-12 for y in l.y)
    end
    @test allunique((l.n, l.k) for l in td.lines)
    @test issorted([l.order for l in td.lines])
    # the unit square to order 2: four integer lines, two half-integer lines and
    # the two diagonals (lines touching only a corner are left out)
    @test length(tune_diagram([0.3, 0.4]; max_order=2, xlims=(0, 1), ylims=(0, 1)).lines) == 8
    @test length(tune_diagram([0.3, 0.4]; footprint=[0.3 0.4; 0.31 0.41]).footprints) == 1
    @test tune_diagram(PLOT_SCANS4[1]).footprints[1].method == :koopman
    @test_throws ArgumentError tune_diagram(PLOT_KA)
    @test_throws ArgumentError tune_diagram(PLOT_KA4; footprint=PLOT_SCANS4[1], methods=(:naff,))

    aa = PLOT_AA
    @test [x.method for x in aa.series] == [:linear, :koopman, :normal_form]
    @test length(aa.turns) == 501 && aa.turns[1] == 0
    dev(m) = maximum(abs, only(x for x in aa.series if x.method == m).deviation)
    @test dev(:koopman) < 1e-3 * dev(:linear)
    @test all(abs(sum(x.deviation)) < 1e-9 * length(x.deviation) for x in aa.series)
    @test length(action_angle(PLOT_KA, PLOT_ORBITS[1]; linear=false).series) == 1
end

if Base.find_package("Makie") !== nothing
    include("makie.jl")
else
    @info "Makie is not available; skipping the Makie extension tests"
end
if Base.find_package("PlotlyBase") !== nothing
    include("plotly.jl")
else
    @info "PlotlyBase is not available; skipping the PlotlyBase extension tests"
end
