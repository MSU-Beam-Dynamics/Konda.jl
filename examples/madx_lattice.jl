# Koopman analysis of a lattice given as a MAD-X file.
#
# TrackPad reads the file and computes the one-turn Taylor map by TPSA; Konda
# analyses that map.
#
#   julia --project=<env with Konda and TrackPad> examples/madx_lattice.jl [file.madx] [order]
#
# Without arguments it uses the FODO cell with sextupoles shipped with TrackPad.

using Konda, TrackPad
using Printf

file = length(ARGS) >= 1 ? ARGS[1] : joinpath(pkgdir(TrackPad), "examples", "data", "fodo.madx")
ord = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 5

ring, beam = read_madx(file; periodic=true)     # TrackPad: MAD-X → (Lattice, Beam)
m = TaylorMap(ring, beam; order=ord)            # TrackPad TPSA → Konda map about the closed orbit
ka = koopman_analysis(m)
nf = normal_form(m)

println(basename(file), ": ", ka)
println("nearest resonances of the working point:")
for r in resonance_table(linear_tunes(ka); max_order=4)[1:min(end, 4)]
    println("  ", r)
end
println("detuning ∂ν/∂J [1/m]:")
display(detuning(nf))

# compare with tracking at a small amplitude (deviations from the closed orbit)
M = transverse_map(ring, beam)
x0 = [1e-3, 0.0, 5e-4, 0.0]
orb = Konda.orbit(M, x0, 2048)
@printf("\n         tracking (NAFF)   Koopman\n")
for j in 1:2
    @printf("  ν%d     %.9f      %.9f\n", j, tune_naff(orb, ka.normalization, j),
            tune(ka, j, orb[1:64, :]))
end
@printf("\ninvariant fluctuation along the orbit, plane 1:\n")
@printf("  linear action            %.1e\n",
        invariant_fluctuation(z -> to_normal(ka.normalization, z)[1], orb))
@printf("  Koopman |w|              %.1e\n", invariant_fluctuation(eigenfunction(ka, 1), orb))
@printf("  eigenvalue-1 polynomial  %.1e\n", invariant_fluctuation(approximate_invariant(ka, 1), orb))
