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
# an analysis of order N meets the resonances up to order N + 1
const PLOT_WPD = working_point_diagram(PLOT_KA4; max_order=6)
const PLOT_WPD1 = working_point_diagram(PLOT_KA; max_order=6)
# a torus and a lost orbit of the 4-D Hénon map, in 3-D and on a section
const PLOT_G4 = henon_map_4d(0.282, 0.6135)
const PLOT_OV = orbit_view(PLOT_G4, [[0.1, 0.0, 0.1, 0.0], [0.4, 0.0, 0.4, 0.0]]; nturns=1024,
                           bound=1.0)
const PLOT_PS = poincare_section(PLOT_G4, [[0.1, 0.0, 0.1, 0.0], [0.2, 0.0, 0.2, 0.0]];
                                 nturns=20_000)

const PLOT_PS3 = poincare_section(PLOT_G4, [0.24, 0., 0.3, 0.]; nturns=20_000,
                                  plane=2, dims=3, positive=false)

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

    # working-point diagram, two degrees of freedom
    wpd = PLOT_WPD
    @test wpd.tunes ≈ [0.21, 0.31] && wpd.max_order == 6
    r = wpd.nearest[1]
    @test r.n == [3, -2] && r.k == 0 && r.order == 5 && r.distance ≈ 0.01
    # the smallest denominator of the analysis is that of the nearest resonance
    @test 2sin(π * r.distance) ≈ PLOT_KA4.modes[1].min_denominator rtol = 1e-10
    @test length(wpd.nearest) == 3 && issorted([x.distance for x in wpd.nearest])
    @test [x.distance for x in wpd.nearest] ≈
          [t.distance for t in resonance_table(PLOT_KA4; max_order=6, nmax=3)]
    for x in wpd.nearest        # the closest point of the resonance, at Δ / |n|
        @test abs(dot(x.n, x.point) - x.k) < 1e-12
        @test norm(x.point - wpd.tunes) ≈ x.distance / norm(x.n)
    end
    whole, zoom = wpd.windows
    @test whole.xlims == whole.ylims == (0.0, 0.5) && size(whole.distance) == (201, 201)
    for (i, k) in ((40, 130), (150, 17), (201, 1))
        @test whole.distance[i, k] ≈ resonance_table([whole.nu1[i], whole.nu2[k]];
                                                     max_order=6, nmax=1)[1].distance atol = 1e-14
    end
    # the zoom is centred on the working point and holds the nearest resonances
    @test sum(zoom.xlims) / 2 ≈ 0.21 && sum(zoom.ylims) / 2 ≈ 0.31
    @test all(zoom.xlims[1] < x.point[1] < zoom.xlims[2] &&
              zoom.ylims[1] < x.point[2] < zoom.ylims[2] for x in wpd.nearest)
    @test (3, -2) in [(l.n[1], l.n[2]) for l in zoom.lines]
    for w in wpd.windows, l in w.lines
        @test all(abs(l.n[1] * l.x[i] + l.n[2] * l.y[i] - l.k) < 1e-12 for i in 1:2)
    end
    @test length(working_point_diagram([0.21, 0.31]; zoom=false).windows) == 1
    @test working_point_diagram([0.21, 0.31]; zoom=0.05).windows[2].xlims == (0.16, 0.26)
    @test size(working_point_diagram([0.21, 0.31]; n=21).windows[2].distance) == (21, 21)
    @test occursin("nearest 3ν₁ − 2ν₂ = 0 at distance 0.01", sprint(show, wpd))
    # negative tunes: the half cell below zero; a working point on a resonance
    wn = working_point_diagram([-0.3, 0.2])
    @test wn.windows[1].xlims == (-0.5, 0.0) && wn.windows[1].ylims == (0.0, 0.5)
    @test wn.nearest[1].distance < 1e-12 && wn.nearest[1].point ≈ [-0.3, 0.2]
    @test wn.windows[2].xlims[2] - wn.windows[2].xlims[1] > 0
    @test isempty(working_point_diagram([0.21, 0.31]; nearest=0).nearest)
    @test_throws ArgumentError working_point_diagram([0.1, 0.2, 0.3])
    @test_throws ArgumentError working_point_diagram([0.2]; max_order=0)
    @test_throws ArgumentError working_point_diagram([0.2]; nearest=-1)

    # one degree of freedom: the tune axis
    w1 = PLOT_WPD1
    @test w1.nearest[1].n == [5] && w1.nearest[1].k == 1 && w1.nearest[1].distance ≈ 0.075
    @test w1.nearest[1].point ≈ [0.2]
    @test length(w1.windows) == 1 && isempty(w1.windows[1].nu2)
    @test size(w1.windows[1].distance) == (1001, 1)
    @test Konda._working_point_distance(w1) ≈ 0.075
    @test all(l.x[1] == l.x[2] == l.k / l.n[1] for l in w1.windows[1].lines)
    @test [l.k // l.n[1] for l in w1.windows[1].lines if l.order == 5] == [1 // 5, 2 // 5]
    # order 9 meets 9ν₁ = 2, at 0.065
    w10 = working_point_diagram(PLOT_KA; max_order=10)
    @test 2sin(π * w10.nearest[1].distance) ≈ PLOT_KA.modes[1].min_denominator rtol = 1e-10
    @test Konda._resonance_label([3, -2], 0) == "3ν₁ − 2ν₂ = 0"
    @test Konda._resonance_label([-1, 4], -1) == "−ν₁ + 4ν₂ = −1"
    @test Konda._resonance_label([5], 1) == "5ν₁ = 1"

    aa = PLOT_AA
    @test [x.method for x in aa.series] == [:linear, :koopman, :normal_form]
    @test length(aa.turns) == 501 && aa.turns[1] == 0
    dev(m) = maximum(abs, only(x for x in aa.series if x.method == m).deviation)
    @test dev(:koopman) < 1e-3 * dev(:linear)
    @test all(abs(sum(x.deviation)) < 1e-9 * length(x.deviation) for x in aa.series)
    @test length(action_angle(PLOT_KA, PLOT_ORBITS[1]; linear=false).series) == 1
end

@testset "orbit views and Poincaré sections" begin
    G = PLOT_G4
    starts = [[0.1, 0.0, 0.1, 0.0], [0.037, 0.0, 0.19, 0.0], [0.4, 0.0, 0.4, 0.0]]
    v = orbit_view(G, starts; nturns=1024, bound=1.0)
    @test v.coordinates == (1, 2, 3) && v.color == 4 && v.nturns == 1024
    @test v.lost == [false, false, true]
    @test v.orbits[1] == orbit(G, starts[1], 1024) && size(v.orbits[1]) == (1025, 4)
    n3 = size(v.orbits[3], 1) - 1
    @test n3 < 1024 && v.orbits[3] == orbit(G, starts[3], 1024; bound=1.0)
    # the tunes and diffusion of frequency_map, from the same halves of the orbits
    fm = frequency_map(G, starts; nturns=1024, bound=1.0)
    @test v.tunes[1:2, :] == fm.tunes[1:2, :] && v.diffusion[1:2] == fm.diffusion[1:2]
    @test all(isnan, v.tunes[3, :]) && isnan(v.diffusion[3]) && isnan(fm.diffusion[3])
    @test v.diffusion[1] < -8                                   # a torus
    # a degree of freedom at rest has no tune and no part in the diffusion
    o1 = orbit(G, [0.1, 0.0, 0.0, 0.0], 1024)
    a, b = tune_naff(o1[1:512, :], 1), tune_naff(o1[513:1024, :], 1)
    w = orbit_view(G, [0.1, 0.0, 0.0, 0.0]; nturns=1024)
    @test w.tunes[1, 1] == a && isnan(w.tunes[1, 2])
    @test w.diffusion[1] ≈ log10(abs(tune_difference(a, b)) + 1e-16)
    # the colours: p₂ on one symmetric scale, set by the orbits kept and the lost start
    m = max(maximum(abs, v.orbits[1][:, 4]), maximum(abs, v.orbits[2][:, 4]), abs(starts[3][4]))
    @test v.colorrange == (-m, m)
    # without a bound a lost orbit runs off, but not into the colour scale
    vinf = orbit_view(G, starts[[1, 3]]; nturns=1024)
    @test vinf.lost == [false, true] && maximum(abs, vinf.orbits[2]) > 1e100
    @test all(isfinite, vinf.orbits[2]) && vinf.colorrange == (-1, 1) .* maximum(abs, v.orbits[1][:, 4])
    # from tracked orbits: cut at nturns; a shorter orbit counts as lost
    @test orbit_view(orbit(G, starts[1], 2048); nturns=1024).tunes == v.tunes[1:1, :]
    u = orbit_view([orbit(G, starts[1], 1024), orbit(G, starts[2], 600)])
    @test u.nturns == 1024 && u.lost == [false, true] && u.tunes[1, :] == v.tunes[1, :]
    @test orbit_view(vcat(orbit(G, starts[1], 99), fill(NaN, 3, 4))).orbits[1] == orbit(G, starts[1], 99)
    # axes and colour
    @test orbit_view(G, starts[1]; nturns=64, coordinates=(1, 3, 4)).color == 2
    @test orbit_view(G, starts[1]; nturns=64, coordinates=(2, 4, 1), color=3).color == 3
    @test_throws ArgumentError orbit_view(G, starts[1]; coordinates=(1, 1, 3))
    @test_throws ArgumentError orbit_view(G, starts[1]; coordinates=(1, 2, 5))
    @test_throws ArgumentError orbit_view(G, starts[1]; color=0)
    @test_throws ArgumentError orbit_view(PLOT_F, [0.1, 0.0])          # one degree of freedom
    @test_throws ArgumentError orbit_view(Matrix{Float64}[])
    @test sprint(show, v) == "OrbitView(3 orbit(s) in (x₁, p₁, x₂) coloured by p₂, 1024 turns, 1 lost)"
    @test Konda._orbit_title(v, 3) == "start (0.4, 0, 0.4, 0)\nlost after $n3 turns"
    @test startswith(Konda._orbit_title(v, 1), "start (0.1, 0, 0.1, 0)\nν = (0.28")
    @test occursin("ν = (0.", Konda._orbit_title(w, 1)) && occursin(", –), log₁₀", Konda._orbit_title(w, 1))

    # sections: tracking without storing gives the points of the stored orbits
    ps = poincare_section(G, starts; nturns=20_000, bound=1.0)
    po = poincare_section([orbit(G, z, 20_000; bound=1.0) for z in starts]; nturns=20_000)
    @test ps.points == po.points && ps.turns == po.turns && ps.scale == po.scale
    @test ps.tracked == po.tracked == [20_000, 20_000, n3] && ps.nturns == po.nturns == 20_000
    # the points are the turns in the slab |p₂| ≤ 0.01 max |p₂| with x₂ > 0, and only those
    for (i, z) in enumerate(starts)
        o = orbit(G, z, 20_000; bound=1.0)
        @test ps.scale[i, :] == vec(maximum(abs, o[:, [2, 4]]; dims=1))
        on = [k - 1 for k in axes(o, 1) if abs(o[k, 4]) <= 0.01 * ps.scale[i, 2] && o[k, 3] > 0]
        @test ps.turns[i] == on && ps.points[i] == o[on .+ 1, :]
    end
    @test ps.turns[1][1] == 0                                    # the start (p₂ = 0, x₂ > 0)
    @test 40 < length(ps.turns[1]) < 120                         # of the order of 20000 ⋅ 0.01/π
    # The 3-D display preserves all samples and omits the slab momentum.
    @test Konda._section_coordinates(poincare_section(ps; dims=3)) == (1, 2, 3)
    @test Konda._section_coordinates(PLOT_PS3) == (3, 4, 1)
    projected = poincare_section(PLOT_PS3; dims=2)
    @test projected.points === PLOT_PS3.points && projected.turns === PLOT_PS3.turns
    @test !projected.positive && Konda._section_label(projected) == "p₁ = 0"
    ref = orbit(G, [0.24, 0., 0.3, 0.], 20_000)
    rows = findall(abs.(ref[:, 2]) .<= 0.01 * maximum(abs, ref[:, 2]))
    @test only(PLOT_PS3.points) == ref[rows, :] && only(PLOT_PS3.turns) == rows .- 1
    @test any(<(0), ref[rows, 1]) && any(>(0), ref[rows, 1])
    @test poincare_section(ref; plane=2, dims=3, positive=false).points == PLOT_PS3.points
    @test_throws ArgumentError poincare_section(ps; dims=4)
    @test_throws ArgumentError poincare_section(zeros(2, 6); dims=3)
    # the 4-D McMillan map is integrable: on p₂ = 0 the angular momentum
    # K₂ = x₁p₂ − x₂p₁ gives x₂ = −K₂/p₁, and the section is the curve K₁ = c₁ of
    # (x₁, p₁); the points approach it in proportion to the width of the slab
    K1, K2 = mcmillan_invariants_4d(1.6, 1.0)
    z0 = [0.4, 0.0, 0.0, 0.3]
    c1, c2 = K1(z0), K2(z0)
    distance(wd) = maximum(abs(K1([z[1], z[2], -c2 / z[2], 0.0]) / c1 - 1)
                           for z in eachrow(poincare_section(mcmillan_map_4d(1.6, 1.0), z0;
                                                             nturns=100_000, width=wd).points[1]))
    d2, d3 = distance(1e-2), distance(1e-3)
    @test d2 < 2.5e-2 && d3 < 2.5e-3 && d3 < 0.2d2
    # three degrees of freedom: two slabs; any plane
    s, c = sin.(2π .* (0.21, 0.32, 0.43)), cos.(2π .* (0.21, 0.32, 0.43))
    R6 = z -> [c[1] * z[1] + s[1] * z[2], -s[1] * z[1] + c[1] * z[2], c[2] * z[3] + s[2] * z[4],
               -s[2] * z[3] + c[2] * z[4], c[3] * z[5] + s[3] * z[6], -s[3] * z[5] + c[3] * z[6]]
    p6 = poincare_section(R6, [0.1, 0.0, 0.2, 0.0, 0.3, 0.0]; nturns=10^6, plane=2, width=0.02)
    # All requested sections share two passes. Compare with the stored
    # trajectory and count calls independently of the number of planes.
    calls = Ref(0)
    counted(z) = (calls[] += 1; R6(z))
    z6 = [0.1, 0.0, 0.2, 0.0, 0.3, 0.0]
    batch = poincare_section(counted, z6; plane=(3, 1, 2), nturns=1000, width=0.02)
    @test calls[] == 2000
    @test [s.plane for s in batch] == [3, 1, 2]
    stored = poincare_section(orbit(R6, z6, 1000); plane=1:3, width=0.02)
    for s in batch
        ref = stored[s.plane]
        @test s.turns == ref.turns && s.points == ref.points && s.scale == ref.scale
    end
    @test only(poincare_section(G, starts; plane=[1], nturns=20_000, bound=1.0)).turns == ps.turns
    @test_throws ArgumentError poincare_section(G, starts; plane=Int[])
    @test_throws ArgumentError poincare_section(G, starts; plane=1:3)
    @test Konda._section_label(p6) == "p₁ = p₃ = 0, x₁, x₃ > 0"
    P = p6.points[1]
    @test size(P, 1) > 10 && all(abs.(P[:, [2, 6]]) .<= 0.02 .* p6.scale[1, [1, 3]]')
    @test all(P[:, [1, 5]] .> 0)
    @test all(r -> hypot(r[3], r[4]) ≈ 0.2, eachrow(P))         # the circle of the rotation
    @test sprint(show, PLOT_PS) == "PoincareSection(plane 1, 2 orbit(s), " *
                                   "$(sum(length, PLOT_PS.turns)) point(s) on p₂ = 0, x₂ > 0, width 0.01)"
    @test isempty(poincare_section(G, [0.1, 0.0, 0.0, 0.0]; nturns=1000).turns[1])  # at rest
    @test_throws ArgumentError poincare_section(G, starts[1]; width=0)
    @test_throws ArgumentError poincare_section(G, starts[1]; plane=3)
    @test_throws ArgumentError poincare_section(PLOT_F, [0.1, 0.0])
    @test_throws ArgumentError poincare_section(G, [NaN, 0.0, 0.1, 0.0])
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
