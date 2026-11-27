# The Hénon map analysed with every tool in Konda, with the methods compared
# against each other and against tracking:
#
#    1. the map: Taylor expansion, linear normalisation, inverse, composition
#    2. the Koopman matrix from the Taylor map and from tracking data (EDMD)
#    3. the Koopman eigenfunction at one point: phase advance, tune, action
#    4. tunes against amplitude: Koopman, normal form, invariant flows, NAFF
#    5. invariant quality: linear action, Koopman, normal form, eigenvalue-1
#    6. convergence with the truncation order
#    7. Koopman subspaces and the square-matrix (Jordan) method
#    8. invariant flows: the tune from |w|²/2 without tracking
#    9. resonances: nearest resonances, driving terms, a working point near 1/3
#   10. the same comparisons as plot-ready results
#
#   julia --project=. examples/henon.jl

using Konda
using LinearAlgebra
using Printf
using StaticArrays: SVector

section(title) = println("\n", title, "\n", "─"^length(title))

# relative error of the linear law  F ∘ M = B F  of a Koopman subspace at x
law_residual(s, M, x) = (F = [g(x) for g in s.functions];
                         maximum(abs, [g(M(x)) for g in s.functions] - s.B * F) / maximum(abs, F))

ν = 0.215
f = henon_map(ν)                       # (x, p) ↦ R(2πν)(x, p - x²)
m = TaylorMap(f, 2, 9)                 # Taylor map to order 9 (exact: f is quadratic)
x0 = [0.2, 0.0]                        # the reference starting point

# ---------------------------------------------------------------------------
section("1. The map")

println(m)
@printf("Taylor map against the function:  |m(x0) - f(x0)|    = %.1e\n",
        maximum(abs, m(x0) - f(x0)))
mi = inverse(m)                        # truncated inverse (exact here: f⁻¹ is quadratic too)
@printf("inverse map:                      |m⁻¹(f(x0)) - x0|  = %.1e\n",
        maximum(abs, mi(f(x0)) - x0))
m2 = compose(m, m)                     # the two-turn map
@printf("two-turn map compose(m, m): linear tune %.3f = 2ν\n",
        only(linear_tunes(linear_normalization(m2))))

lin = linear_normalization(m)          # complex normal coordinate z = x̂ - i p̂
println(lin)
z0 = only(to_normal(lin, x0))
J0 = abs2(z0) / 2                      # linear action at x0
@printf("z(x0) = %.4f %+.4fi,  linear action |z|²/2 = %.6f\n", real(z0), imag(z0), J0)

# ---------------------------------------------------------------------------
section("2. The Koopman matrix: Taylor map against tracking data (EDMD)")

b4 = MonomialBasis(2, 4)               # the 15 monomials of degree ≤ 4
K4 = koopman_matrix(TaylorMap(f, 2, 4))   # (ψᵢ ∘ M)(x) = Σⱼ K[i, j] ψⱼ(x), truncated
grid = range(-0.3, 0.3; length=15)
X = reduce(vcat, ([x p] for x in grid for p in grid))             # 225 starting points
Y = reduce(vcat, (permutedims(f(X[i, :])) for i in axes(X, 1)))   # their images
Ke = edmd_matrix(b4, X, Y)             # least-squares fit to the 225 pairs, block triangular
low = 1:last(b4.blocks[3])             # degree ≤ 2: the images stay within degree 4
high = first(b4.blocks[4]):b4.N        # degree 3–4: the images reach degree 8
@printf("%-50s max |K - K_EDMD| = %.1e\n", "rows of degree ≤ 2 (exact in both):",
        maximum(abs, K4[low, :] - Ke[low, :]))
@printf("%-50s max |K - K_EDMD| = %.1e\n", "rows of degree 3–4 (Taylor truncates, EDMD fits):",
        maximum(abs, K4[high, :] - Ke[high, :]))
# M(0) = 0, so ψᵢ ∘ M has no monomial of lower degree than ψᵢ: the blocks below
# the diagonal vanish. edmd_matrix enforces this; a free fit does not.
Kfree = edmd_matrix(b4, X, Y; triangular=false)
below = [b4.degree[i] > b4.degree[j] for i in 1:b4.N, j in 1:b4.N]
@printf("%-50s max |K_EDMD| = %.1e (block triangular), %.1e (free fit)\n",
        "blocks below the diagonal (zero for M(0) = 0):",
        maximum(abs, Ke[below]), maximum(abs, Kfree[below]))

# ---------------------------------------------------------------------------
section("3. The Koopman eigenfunction at one point")

ka = koopman_analysis(m)               # Koopman eigenfunctions
println(ka)
println(ka.modes[1])
@printf("Koopman matrix in normal coordinates: %d × %d, upper triangular: %s\n",
        size(ka.K)..., istriu(ka.K))
@printf("algebraic residual of W K = B W: %.1e\n", koopman_residual(ka, 1))

w = eigenfunction(ka, 1)               # w(x, p) ≈ √(2J) exp(iθ)
φ = phase_advance(ka, 1, x0)           # w(M x) ≈ exp(2πiν + iφ) w(x)
@printf("phase advance φ(x0) = %.3e %+.3ei  (real part: tune shift × 2π; imaginary: non-invariance)\n",
        real(φ), imag(φ))
@printf("tune(ka, 1, x0)            = %.9f  (ν + Re φ/2π = %.9f)\n",
        tune(ka, 1, x0), ν + real(φ) / 2π)
@printf("arg(w(f(x0))/w(x0)) / 2π   = %.9f  (one tracked turn)\n",
        angle(w(f(x0)) / w(x0)) / 2π)
@printf("action(ka, 1, x0) = |w|²/2 = %.9f  (linear action %.9f)\n", action(ka, 1, x0), J0)

# ---------------------------------------------------------------------------
section("4. Tunes against amplitude")

nf = normal_form(m)                    # classical normal form
K = invariant(ka, 1)                   # |w|²/2
I1 = approximate_invariant(ka, 1)      # eigenvalue-1 invariant, led by the linear action
amps = (0.05, 0.1, 0.2, 0.3, 0.4)
orbits = Dict(a => orbit(f, [a, 0.0], 4096) for a in amps)

println("NAFF on 4096 turns, and every other tune as its difference from it:")
@printf("  %-4s  %-11s  %8s  %8s  %8s  %8s  %11s  %8s\n", "x0", "NAFF 4096",
        "NAFF 64", "Koopman", "Koop. 64", "norm. 64", "flow |w|²/2", "flow I₁")
for a in amps
    orb, x = orbits[a], [a, 0.0]
    νn = tune_naff(orb)
    @printf("  %.2f  %.9f  %+8.1e  %+8.1e  %+8.1e  %+8.1e  %+11.1e  %+8.1e\n", a, νn,
            tune_naff(orb[1:65, :]) - νn,             # NAFF on 64 turns
            tune(ka, 1, x) - νn,                      # Koopman, from the start point alone
            tune(ka, 1, orb[1:64, :]) - νn,           # Koopman, averaged over 64 turns
            tunes(nf, orb[1:64, :])[1] - νn,          # normal form, averaged over 64 turns
            invariant_flow_tunes(f, K, x).tunes[1] - νn,
            invariant_flow_tunes(f, I1, x).tunes[1] - νn)
end
println("NAFF 64: NAFF on the first 64 turns only. Koopman: from the start point alone.\n",
        "Koop./norm. 64: averaged over the first 64 turns. flow: invariant_flow_tunes from\n",
        "|w|²/2 or from the eigenvalue-1 invariant I₁, with no tracking.")
@printf("detuning ∂ν/∂J from the normal form: %.6f\n", detuning(nf)[1, 1])
@printf("naff on the real signal x(n) at x0 = 0.2: %.9f\n", naff(orbits[0.2][:, 1]))

# ---------------------------------------------------------------------------
section("5. Invariant quality: relative fluctuation std/mean along 4096 turns")

println("  x0    linear |z|²/2   Koopman |w|²/2   normal form |ζ|²/2   eigenvalue-1 I₁")
for a in amps
    orb = orbits[a]
    @printf("  %.2f  %.2e        %.2e         %.2e             %.2e\n", a,
            invariant_fluctuation(x -> abs2(only(to_normal(lin, x))) / 2, orb),
            invariant_fluctuation(K, orb),
            invariant_fluctuation(x -> actions(nf, x)[1], orb),
            invariant_fluctuation(I1, orb))
end

# ---------------------------------------------------------------------------
section("6. Convergence with the truncation order (orbit from x0)")

ref = orbits[0.2]                      # the orbit from x0
νref = tune_naff(ref)
println("  order  monomials  |ν - ν_NAFF|  fluct. |w|²/2  fluct. I₁")
for n in 3:12
    k = koopman_analysis(TaylorMap(f, 2, n))
    @printf("  %5d  %9d  %.2e      %.2e       %.2e\n", n, size(k.K, 1),
            abs(tune(k, 1, ref[1:64, :]) - νref),
            invariant_fluctuation(invariant(k, 1), ref),
            invariant_fluctuation(approximate_invariant(k, 1), ref))
end
println("I₁ at order n + 1 fluctuates about as much as |w|²/2 at order n.")

# ---------------------------------------------------------------------------
section("7. Koopman subspaces and the square-matrix (Jordan) method")

println("  n     eigenvalue  dimension  Jordan blocks  residual of F∘M = B F at x0")
for (n, name) in (([1], "λ"), ([0], "1"), ([2], "λ²"))
    s = koopman_subspace(ka, n)
    @printf("  %-4s  %-10s  %9d  %-13s  %.1e\n", string(n), name, length(s.indices),
            string(jordan_form(ka, s).blocks), law_residual(s, f, x0))
end
inv = approximate_invariants(ka)       # the eigenvalue-1 subspace, as real invariants
@printf("eigenvalue-1 subspace: B = I to %.1e, functions led by |z|^(2k) for k = %s\n",
        inv.defect, join((e[1] for e in inv.exponents), ", "))

jf = jordan_form(ka, 1)                # L. H. Yu's square-matrix method at λ
w0, w1 = jf.functions[1], jf.functions[2]
c = -im * w1(x0) / w0(x0)
@printf("square-matrix phase advance -i w₁/w₀ = %.9e %+.3ei\n", real(c), imag(c))
@printf("Koopman phase_advance(ka, 1, x0)      = %.9e %+.3ei\n", real(φ), imag(φ))
println("the Jordan chain w⁽ᵏ⁾ = Lᵏ w decays like (iφ)ᵏ:")
for k in 1:4
    ck = chain_function(ka, 1, k)(x0) / w(x0)
    @printf("  k = %d   |w⁽ᵏ⁾/w|  = %.3e   |φ|ᵏ = %.3e\n", k, abs(ck), abs(φ)^k)
end

# ---------------------------------------------------------------------------
section("8. Invariant flows: the tune from |w|²/2 without tracking")

r = invariant_flow_tunes(f, K, x0)     # Danilov's formula for one degree of freedom
τ, T = only(r.tau), only(r.T)
@printf("flow time of one turn τ = %.6f, of a closed loop T = %.6f\n", τ, T)
@printf("ν = τ/T = %.9f  (NAFF %.9f)\n", r.tunes[1], νref)
@printf("hamiltonian_flow(K, x0, τ) - f(x0): %.1e   hamiltonian_flow(K, x0, T) - x0: %.1e\n",
        maximum(abs, hamiltonian_flow(K, x0, τ) - f(x0)), maximum(abs, hamiltonian_flow(K, x0, T) - x0))
v = symplectic_gradient(K, SVector{2}(x0))   # takes a static vector
@printf("vector field of the flow at x0: (ẋ, ṗ) = (%.4f, %.4f)\n", v...)

# ---------------------------------------------------------------------------
section("9. Resonances")

println("nearest resonances n·ν = k of ν = $ν:")
for row in resonance_table(ka; max_order=6, nmax=3)
    @printf("  n = %-5s  |n·ν - k| = %.4f\n", string(row.n), row.distance)
end
println("largest distortions of the invariant curve at |z| = 0.3:")
for row in driving_terms(ka, 1; amplitude=0.3, nmax=4)
    @printf("  z^%d z̄^%d   resonance n = %-5s  size %.3f  denominator %.3f\n",
            row.exponents..., string(row.n), row.size, row.denominator)
end

# Close to the third-order resonance the non-resonant eigenfunction divides by a
# small denominator. Keeping the resonance in the subspace removes it: the
# subspace then obeys its linear law F ∘ M = B F, which describes the resonant
# motion, but |w| alone is no longer invariant.
νr = 0.332
g = henon_map(νr)
mg = TaylorMap(g, 2, 7)
k0 = koopman_analysis(mg)
kr = koopman_analysis(mg; resonances=[[3]])
println("\nν = $νr, near 3ν = 1:")
println("  without resonances:     ", k0.modes[1])
row = first(driving_terms(k0, 1; amplitude=0.02, nmax=1))
@printf("    largest driving term z^%d z̄^%d: resonance n = %s, denominator %.4f\n",
        row.exponents..., string(row.n), row.denominator)
println("  with resonances=[[3]]:  ", kr.modes[1])
println("  normal form:            ", normal_form(mg; resonances=[[3]]))
s0, sr = koopman_subspace(k0, 1), koopman_subspace(kr, 1)
println("    x0     residual of F∘M = B F         fluctuation of |w|")
println("           non-resonant  resonant        non-resonant  resonant")
for a in (0.005, 0.01, 0.02)
    x, orb = [a, 0.0], orbit(g, [a, 0.0], 1000)
    @printf("    %.3f  %.1e       %.1e         %.1e       %.1e\n", a,
            law_residual(s0, g, x), law_residual(sr, g, x),
            invariant_fluctuation(eigenfunction(k0, 1), orb),
            invariant_fluctuation(eigenfunction(kr, 1), orb))
end

# ---------------------------------------------------------------------------
section("10. The same comparisons as plot-ready results")

scan = amplitude_scan(ka, 0.02:0.02:0.6; map=f, normal_form=nf)
println(scan)
println("Its last rows show where the analysis stops: once the tracked tune locks to 1/5\n",
        "the orbits lie in the islands of the 5ν = 1 resonance, the nearest one in section 9,\n",
        "and |w| is no longer invariant.")
show6(v) = isnan(v) ? "lost    " : @sprintf("%.6f", v)
println("  x0    Koopman   normal f. NAFF      fluct. |w|")
for i in findall(≥(0.4 - 1e-9), scan.amplitude)
    println("  ", @sprintf("%.2f", scan.amplitude[i]), "  ", show6(scan.koopman[i, 1]), "  ",
            show6(scan.normal_form[i, 1]), "  ", show6(scan.tracking[i, 1]), "  ",
            isnan(scan.fluctuation_koopman[i, 1]) ? "" : @sprintf("%.1e", scan.fluctuation_koopman[i, 1]))
end
println(phase_portrait(ka, [orbits[a] for a in amps]))
aa = action_angle(ka, orbits[0.2]; normal_form=nf)
println(aa)
for s in aa.series
    @printf("  largest relative change of the %-11s action along the orbit: %.1e\n",
            string(s.method), maximum(abs, s.deviation))
end
println("With CairoMakie or PlotlyJS loaded, plot(scan), plot(portrait) and plot(aa) draw\n",
        "these as figures; see examples/plotting.jl.")
