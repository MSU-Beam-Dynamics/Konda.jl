using TrackPad

@testset "TrackPad lattice" begin
    beam = Beam(3.0e9)
    ring = Lattice(AbstractElement[
        Quadrupole(0.5, 0.9; name=:QF), Drift(0.6),
        SBend(1.2, 2π / 40; name=:B), Drift(0.6),
        Sextupole(0.2, 3.0; name=:SF), Drift(0.6),
        Quadrupole(0.5, -0.9; name=:QD), Drift(0.6),
        SBend(1.2, 2π / 40; name=:B), Drift(0.6),
        Sextupole(0.2, -3.0; name=:SD), Drift(0.6),
    ]; periodic=true)

    m = TaylorMap(ring, beam; order=5)
    @test nvars(m) == 4 && order(m) == 5
    @test maximum(abs, constant_part(m)) < 1e-12
    M = transverse_map(ring, beam)
    x0 = [2e-3, 0.0, 1e-3, 0.0]
    @test m(x0) ≈ M(x0) atol = 1e-9

    ka = koopman_analysis(m)
    qx, qy = gettune(ring, beam)
    @test linear_tunes(ka) ≈ [qx, qy] atol = 1e-8

    orb = Konda.orbit(M, x0, 2048)
    νn = [tune_naff(orb, ka.normalization, 1), tune_naff(orb, ka.normalization, 2)]
    @test tunes(ka, orb[1:64, :]) ≈ νn atol = 1e-8
    @test invariant_fluctuation(eigenfunction(ka, 1), orb) < 1e-7
    @test invariant_fluctuation(eigenfunction(ka, 2), orb) < 1e-7
    @test invariant_fluctuation(z -> to_normal(ka.normalization, z)[1], orb) > 1e-3

    nf = normal_form(m)
    @test tunes(nf, orb[1:64, :]) ≈ νn atol = 1e-8

    # plot-ready scan through the same point, tracked on the lattice
    scan = amplitude_scan(ka, [1e-3, 2e-3]; map=M, direction=[1, 0, 0.5, 0], normal_form=nf,
                          nturns=2048)
    @test scan.points[2, :] == x0
    @test maximum(abs, scan.koopman - scan.tracking) < 1e-7
    @test maximum(abs, scan.normal_form - scan.tracking) < 1e-7
    @test all(scan.fluctuation_koopman .< 1e-7 .< scan.fluctuation_linear)
    @test detuning(nf) ≈ Matrix(twiss(ring, beam; detuning=true).detuning) rtol = 2e-2

    # off-momentum map: the linear tunes follow the chromaticity
    dp = 1e-3
    ξx, ξy = getchrom(ring, beam)
    mdp = TaylorMap(ring, beam; order=2, dp=dp)
    @test maximum(abs, constant_part(mdp)) < 1e-10
    @test linear_tunes(koopman_analysis(mdp)) ≈ [qx + ξx * dp, qy + ξy * dp] atol = 2e-5
    @test abs(closed_orbit(ring, beam; dp=dp)[1]) > 1e-6
end
