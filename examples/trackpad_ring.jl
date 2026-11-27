# Koopman analysis of a TrackPad lattice: a FODO ring with sextupoles.
#
# Run in an environment that has Konda and TrackPad, for example
#   julia --project=env -e 'using Pkg; Pkg.develop(path="."); Pkg.add(url="https://github.com/MSU-Beam-Dynamics/TrackPad.jl")'
#   julia --project=env examples/trackpad_ring.jl

using Konda, TrackPad
using Printf

beam = Beam(3.0e9)
ring = Lattice(AbstractElement[
    Quadrupole(0.5, 0.9; name=:QF), Drift(0.6),
    SBend(1.2, 2π / 40; name=:B), Drift(0.6),
    Sextupole(0.2, 3.0; name=:SF), Drift(0.6),
    Quadrupole(0.5, -0.9; name=:QD), Drift(0.6),
    SBend(1.2, 2π / 40; name=:B), Drift(0.6),
    Sextupole(0.2, -3.0; name=:SD), Drift(0.6),
]; periodic=true)

m = TaylorMap(ring, beam; order=5)     # 4-D map about the closed orbit, via TPSA
M = transverse_map(ring, beam)         # the tracked map, for comparison
ka = koopman_analysis(m)
nf = normal_form(m)

println(ka)
println("detuning ∂ν/∂J [1/m]:")
display(detuning(nf))

x0 = [2e-3, 0.0, 1e-3, 0.0]
orb = Konda.orbit(M, x0, 2048)         # `Konda.` because TrackPad exports names too
@printf("\n         tracking (NAFF)   Koopman\n")
for j in 1:2
    @printf("  ν%d     %.9f      %.9f\n", j, tune_naff(orb, ka.normalization, j),
            tune(ka, j, orb[1:64, :]))
end
@printf("\ninvariant fluctuation along the orbit: linear %.1e, Koopman %.1e\n",
        invariant_fluctuation(z -> to_normal(ka.normalization, z)[1], orb),
        invariant_fluctuation(eigenfunction(ka, 1), orb))
