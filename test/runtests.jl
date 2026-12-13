using Konda
using Test
using LinearAlgebra

@testset "Konda" begin

@testset "basis and Taylor maps" begin
    b = MonomialBasis(3, 4)
    @test b === MonomialBasis(3, 4)
    @test b.N == binomial(7, 3)
    z = [0.3, -0.2, 0.7]
    mono = monomials(b, z)
    @test all(mono[i] ≈ prod(z .^ exponents(b, i)) for i in 1:b.N)
    @test monomial_index(b, [1, 0, 2]) == findfirst(i -> exponents(b, i) == [1, 0, 2], 1:b.N)
    @test_throws ArgumentError monomial_index(b, [3, 3, 3])

    f = henon_map(0.215)
    m = TaylorMap(f, 2, 5)
    x = [0.12, -0.07]
    @test m(x) ≈ f(x) atol = 1e-15
    @test linear_part(m) ≈ [cos(2π * 0.215) sin(2π * 0.215); -sin(2π * 0.215) cos(2π * 0.215)]
    @test iszero(constant_part(m))

    # composition and inverse are exact for polynomials within the order
    m2 = compose(m, m)
    @test m2(x) ≈ f(f(x)) atol = 1e-14
    id = compose(m, inverse(m))
    @test id(x) ≈ x atol = 1e-6             # truncation error only
    @test id.c[:, 2:3] ≈ I
    @test maximum(abs, id.c[:, 4:end]) < 1e-12

    # expansion about a point that is not the origin
    g = z -> [z[1] + z[2]^2, z[2] + 1.0]
    mc = TaylorMap(g, 2, 3; center=[1.0, 2.0])
    @test constant_part(mc) ≈ [4.0, 1.0]
    @test mc([0.1, 0.2]) ≈ g([1.1, 2.2]) - [1.0, 2.0]

    # restriction to a subset of the variables
    m4 = TaylorMap(henon_map_4d(0.21, 0.31), 4, 3)
    mx = restrict(m4, 1:2)
    @test mx([0.1, 0.05]) ≈ henon_map_4d(0.21, 0.31)([0.1, 0.05, 0.0, 0.0])[1:2]

    # observables
    w = PolyFunction(m.basis, [cos(3i) for i in 1:m.basis.N])   # fixed, so the truncation error is too
    @test compose(w, m)(x) ≈ w(m(x)) atol = 1e-5
    @test (w * w)(1e-2 * x) ≈ w(1e-2 * x)^2 rtol = 1e-8
end

@testset "linear normalisation" begin
    n = linear_normalization(TaylorMap(henon_map(0.215), 2, 2))
    @test n.tunes ≈ [0.215]
    @test to_normal(n, [0.3, 0.1]) ≈ [0.3 - 0.1im]
    @test from_normal(n, [0.3 - 0.1im]) ≈ [0.3, 0.1]

    # a Courant–Snyder matrix: |z|² is twice the action
    β, α, μ = 7.0, -1.3, 2π * 0.31
    γ = (1 + α^2) / β
    J = [cos(μ)+α*sin(μ) β*sin(μ); -γ*sin(μ) cos(μ)-α*sin(μ)]
    n = linear_normalization(J)
    @test n.tunes ≈ [0.31]
    x = [1e-3, 2e-4]
    @test abs2(to_normal(n, x)[1]) ≈ γ * x[1]^2 + 2α * x[1] * x[2] + β * x[2]^2

    # tunes above one half are returned as negative fractional tunes
    @test linear_normalization(TaylorMap(henon_map(0.7), 2, 2)).tunes ≈ [-0.3]
    # equal tunes are accepted
    @test linear_normalization(TaylorMap(mcmillan_map_4d(1.6, 1.0), 4, 2)).tunes ≈
          fill(acos(0.8) / (2π), 2)
    @test_throws ArgumentError linear_normalization([2.0 0.0; 0.0 0.5])
    @test_throws ArgumentError linear_normalization([1.0 1.0; 0.0 1.0])
end

@testset "Koopman matrix" begin
    f = henon_map(0.215)
    m = TaylorMap(f, 2, 6)
    K = koopman_matrix(m)
    b = m.basis
    # defining property, exact for monomials whose image stays within the order
    x = [0.2, -0.1]
    lhs = monomials(b, f(x))
    rhs = K * monomials(b, x)
    low = [i for i in 1:b.N if 2 * b.degree[i] <= b.order]
    @test lhs[low] ≈ rhs[low] atol = 1e-14
    # the truncation is a homomorphism: K(M∘M) = K(M) K(M)
    @test koopman_matrix(compose(m, m)) ≈ K * K atol = 1e-12

    # EDMD on the same dictionary reproduces the exactly representable rows
    b4 = MonomialBasis(2, 4)
    X = hcat([0.3 * cos(k) * sin(1.7k) for k in 1:200], [0.3 * sin(2.3k) for k in 1:200])
    Y = reduce(vcat, (transpose(f(X[i, :])) for i in 1:200))
    Ke = edmd_matrix(b4, X, Y)
    Kt = koopman_matrix(TaylorMap(f, 2, 4))
    @test Ke[1:6, :] ≈ Kt[1:6, :] atol = 1e-10
    # M(0) = 0: no monomial of lower degree in ψᵢ ∘ M, so the blocks below the
    # diagonal vanish exactly; the free fit puts truncation error there
    below = [b4.degree[i] > b4.degree[j] for i in 1:b4.N, j in 1:b4.N]
    @test all(iszero, Ke[below])
    @test Ke[1, :] == [1; zeros(b4.N - 1)]
    Kfree = edmd_matrix(b4, X, Y; triangular=false)
    @test Kfree[1:6, :] ≈ Kt[1:6, :] atol = 1e-10
    @test maximum(abs, Kfree[below]) > 1e-3
    # a linear map is represented exactly on any basis, by both fits
    R = [cos(1.3) sin(1.3); -sin(1.3) cos(1.3)]
    YR = X * transpose(R)
    KR = koopman_matrix(TaylorMap(z -> R * z, 2, 4))
    @test edmd_matrix(b4, X, YR) ≈ KR atol = 1e-10
    @test edmd_matrix(b4, X, YR; triangular=false) ≈ KR atol = 1e-10
end

@testset "Koopman eigenfunctions: Hénon map" begin
    ν = 0.215
    f = henon_map(ν)
    ka = koopman_analysis(TaylorMap(f, 2, 9))
    @test linear_tunes(ka) ≈ [ν]
    @test istriu(ka.K)
    @test koopman_residual(ka, 1) < 1e-12
    w = eigenfunction(ka, 1)

    # small amplitude: agreement with tracking close to NAFF precision
    orb = orbit(f, [0.05, 0.0], 4096)
    @test tune(ka, 1, [0.05, 0.0]) ≈ tune_naff(orb) atol = 1e-9
    @test invariant_fluctuation(w, orb) < 1e-10
    @test action(ka, 1, [1e-4, 0.0]) ≈ 0.5e-8 rtol = 1e-3

    # moderate amplitude: the tune shift is resolved, and the eigenfunction is
    # a far better invariant than the linear action
    orb = orbit(f, [0.2, 0.0], 4096)
    νn = tune_naff(orb)
    @test abs(νn - ν) > 1e-3
    @test tune(ka, 1, orb[1:64, :]) ≈ νn atol = 1e-6
    @test invariant_fluctuation(w, orb) < 1e-5
    @test invariant_fluctuation(z -> complex(z[1], -z[2]), orb) > 1e-2

    # the Jordan chain: w ∘ M = λ exp(L) w on the truncated map
    c1 = chain_function(ka, 1, 1)
    x = [0.03, 0.01]
    @test phase_advance(ka, 1, x) ≈ -im * c1(x) / w(x)
    @test chain_function(ka, 1, 0)(x) ≈ w(x)
    wturn = sum(chain_function(ka, 1, k)(x) / factorial(k) for k in 0:4)
    @test w(f(x)) ≈ ka.modes[1].lambda * wturn rtol = 1e-9

    # higher order improves the invariant
    orb = orbit(f, [0.29, 0.0], 1000)
    fl = [invariant_fluctuation(eigenfunction(koopman_analysis(TaylorMap(f, 2, o)), 1), orb)
          for o in (3, 7, 13)]
    @test fl[1] > fl[2] > fl[3]

    # lowering the order of an existing map
    @test order(koopman_analysis(TaylorMap(f, 2, 9); order=5).map) == 5
    @test_throws ArgumentError koopman_analysis(TaylorMap(z -> f(z) .+ 0.1, 2, 3))
end

@testset "Koopman eigenfunctions: sextupole-octupole map near 1/3" begin
    ν, κ = 1 / 3 + 0.01, 0.1
    f = sextupole_octupole_map(ν, κ)
    q, p = 0.3, -0.2
    @test f([q, p]) ≈ [cospi(2ν) sinpi(2ν); -sinpi(2ν) cospi(2ν)] * [q, p + κ * q^2 + q^3]
    # an unstable period-3 point of the island chain
    z3 = [0.379955931, -0.034644781]
    @test norm(f(f(f(z3))) - z3) < 1e-8

    m = TaylorMap(f, 2, 9)
    ka = koopman_analysis(m)
    @test linear_tunes(ka) ≈ [ν]
    @test koopman_residual(ka, 1) < 1e-12
    orb = orbit(f, [-0.1, 0.0], 4096)
    νn = tune_naff(orb)
    @test abs(νn - ν) > 5e-4
    @test tune(ka, 1, orb[1:64, :]) ≈ νn atol = 1e-8
    @test tunes(normal_form(m), orb[1, :])[1] ≈ νn atol = 1e-8
    @test invariant_fluctuation(eigenfunction(ka, 1), orb) < 1e-6
    @test approximate_invariants(ka).defect < 1e-12
    @test invariant_fluctuation(approximate_invariant(ka, 1), orb) < 1e-6
end

@testset "Koopman eigenfunctions: 4-D Hénon map" begin
    f = henon_map_4d(0.205, 0.318)
    ka = koopman_analysis(TaylorMap(f, 4, 7))
    @test koopman_residual(ka, 1) < 1e-12
    @test koopman_residual(ka, 2) < 1e-12
    x0 = [0.1, 0.0, 0.08, 0.0]
    orb = orbit(f, x0, 4096)
    @test tunes(ka, orb[1:128, :]) ≈ [tune_naff(orb, 1), tune_naff(orb, 2)] atol = 2e-6
    @test invariant_fluctuation(eigenfunction(ka, 1), orb) < 1e-4
    @test invariant_fluctuation(eigenfunction(ka, 2), orb) < 1e-4
    @test actions(ka, 1e-4 * x0) ≈ 1e-8 * [0.005, 0.0032] rtol = 1e-3
end

@testset "near-resonance subspace" begin
    f = henon_map(0.2005)
    m = TaylorMap(f, 2, 9)
    k0 = koopman_analysis(m)
    k1 = koopman_analysis(m; resonances=[[5]])
    @test k0.modes[1].min_denominator < 0.02
    @test k1.modes[1].min_denominator > 1
    @test length(k1.modes[1].indices) > length(k0.modes[1].indices)
    @test koopman_residual(k1, 1) < 1e-12
    @test normal_form(m; resonances=[[5]]).min_denominator > 1
end

@testset "normal form" begin
    f = henon_map(0.215)
    m = TaylorMap(f, 2, 9)
    ka = koopman_analysis(m)
    nf = normal_form(m)
    # conjugacy G ∘ A = A ∘ N and the inverse transformation
    @test compose(ka.G, nf.A).c ≈ compose(nf.A, nf.N).c atol = 1e-12
    @test compose(nf.A, nf.Ainv).c ≈ Konda._identity_coeffs(m.basis, ComplexF64) atol = 1e-12
    # N is a pure amplitude-dependent rotation: only z |z|^2k terms
    b = m.basis
    @test all(iszero(nf.N.c[1, i]) || b.exps[i, 1] == b.exps[i, 2] + 1 for i in 1:b.N)

    x0 = [0.05, 0.0]
    orb = orbit(f, x0, 4096)
    @test tunes(nf, x0) ≈ [tune_naff(orb)] atol = 1e-9
    @test tunes(nf, x0) ≈ tunes(ka, x0) atol = 1e-10
    @test actions(nf, x0) ≈ actions(ka, x0) rtol = 1e-3

    # detuning coefficient against the small-amplitude slope of the tune
    J = 1e-6
    slope = (tunes(nf, [sqrt(2J), 0.0])[1] - 0.215) / actions(nf, [sqrt(2J), 0.0])[1]
    @test detuning(nf)[1, 1] ≈ slope rtol = 1e-4

    f4 = henon_map_4d(0.205, 0.318)
    nf4 = normal_form(TaylorMap(f4, 4, 7))
    d = detuning(nf4)
    @test d ≈ transpose(d) rtol = 1e-10        # symplecticity: ∂νx/∂Jy = ∂νy/∂Jx
    x0 = [0.1, 0.0, 0.08, 0.0]
    orb = orbit(f4, x0, 4096)
    @test tunes(nf4, x0) ≈ [tune_naff(orb, 1), tune_naff(orb, 2)] atol = 2e-6
end

@testset "resonance tools" begin
    t = resonance_table([0.205, 0.318]; max_order=5)
    @test t[1].n == [3, -2] && t[1].order == 5
    @test t[1].distance ≈ abs(3 * 0.205 - 2 * 0.318)
    @test issorted([r.distance for r in t])
    ka = koopman_analysis(TaylorMap(henon_map(0.215), 2, 5))
    # at small amplitude the leading distortions are the quadratic sextupole
    # terms z z̄, z² and z̄², rotating with -ν, +ν and -3ν relative to z
    d = driving_terms(ka, 1; amplitude=0.1, nmax=4)
    @test Set(r.exponents for r in d[1:3]) == Set([[1, 1], [2, 0], [0, 2]])
    @test Set(r.n for r in d[1:3]) == Set([[-1], [1], [-3]])
    @test d[1].denominator ≈ abs(cis(2π * 0.215 * (d[1].n[1] + 1)) - cis(2π * 0.215))
    @test issorted([-r.size for r in d])
    @test resonance_table(ka; max_order=5)[1].n == [5]
end

@testset "NAFF" begin
    @test isnan(naff(fill(0.1, 512)))
    for ν in (0.23456789, -0.4998, 0.4998, -0.31)
        @test naff(cispi.(2ν .* (0:1024))) ≈ ν atol=1e-12
    end
    # At half a bin the rectangular window has positive curvature at the
    # grid point. Test the fallback before mean subtraction shifts the peak.
    x = cispi.(2 * 20.5 / 128 .* (0:127))
    @test Konda._refine_peak(x, 20/128) ≈ 20.5/128 atol=1e-12
    s = [0.7 * cis(2π * 0.23456789 * k) + 0.05 * cis(2π * 0.41 * k) for k in 0:1023]
    @test naff(s) ≈ 0.23456789 atol = 1e-7
    @test naff(real.(s)) ≈ 0.23456789 atol = 1e-6
    @test naff([cis(-2π * 0.31 * k) for k in 0:511]) ≈ -0.31 atol = 1e-8
    # a length that is not a power of two (Bluestein's algorithm for the grid)
    s1000 = [0.7 * cis(2π * 0.23456789 * k) + 0.05 * cis(2π * 0.41 * k) for k in 0:999]
    @test naff(s1000) ≈ 0.23456789 atol = 1e-7
    @test naff(real.(s1000)) ≈ 0.23456789 atol = 1e-6
    # the grid amplitudes by FFT against the direct Fourier sum
    for n in (8, 12, 64, 100, 1025)
        x = [complex(sin(0.3 * k^1.3), cos(0.7 * k)) for k in 0:n-1]
        direct = [abs(sum(x[k+1] * cis(-2π * m * k / n) for k in 0:n-1)) for m in 0:n-1]
        @test Konda._dft_amplitudes(x) ≈ direct rtol = 1e-12
    end
end

@testset "invariant flows" begin
    # the flow of a harmonic oscillator is a rotation
    H = z -> (z[1]^2 + z[2]^2) / 2
    @test hamiltonian_flow(H, [1.0, 0.0], π / 2) ≈ [0.0, -1.0] atol = 1e-10
    @test hamiltonian_flow(H, [1.0, 0.0], -π / 2) ≈ [0.0, 1.0] atol = 1e-10

    # Danilov's formula on the McMillan map, against long-term tracking
    a, b = 1.6, 1.0
    M = mcmillan_map(a, b)
    K = mcmillan_invariant(a, b)
    z0 = [0.5, 0.2]
    @test K(M(z0)) ≈ K(z0)
    r = invariant_flow_tunes(M, K, z0)
    @test maximum(r.residuals) < 1e-10
    @test r.tunes[1] ≈ tune_naff(orbit(M, z0, 4096)) atol = 1e-9
    # small-amplitude limit
    @test invariant_flow_tunes(M, K, [1e-4, 0.0]).tunes[1] ≈ acos(a / 2) / (2π) atol = 1e-7

    # 4-D McMillan map: the benchmark of arXiv:2512.16060, Eq. (27)
    M4 = mcmillan_map_4d(a, b)
    K1, K2 = mcmillan_invariants_4d(a, b)
    z0 = [3.0, 0.5, 1.0, 0.5]
    radius(z) = hypot(z[1], z[3])
    rs = [radius(view(o, :)) for o in eachrow(orbit(M4, z0, 2000))]
    rc = (maximum(rs) + minimum(rs)) / 2
    phases(z) = (complex(radius(z) - rc, -(z[1] * z[2] + z[3] * z[4]) / radius(z)),
                 complex(z[1], z[3]))
    r4 = invariant_flow_tunes(M4, (K1, K2), z0; phases=phases)
    @test maximum(r4.residuals) < 1e-8
    @test r4.tunes ≈ [0.461066585378995, 0.224317222882003] atol = 1e-10
    # restarting from the converged times reproduces the answer
    r4b = invariant_flow_tunes(M4, (K1, K2), z0; T0=r4.T, tau0=r4.tau)
    @test r4b.tunes ≈ r4.tunes atol = 1e-11

    # an approximate invariant from the Koopman analysis
    f = henon_map(0.215)
    ka = koopman_analysis(TaylorMap(f, 2, 9))
    rk = invariant_flow_tunes(f, invariant(ka, 1), [0.2, 0.0])
    @test rk.tunes[1] ≈ tune_naff(orbit(f, [0.2, 0.0], 4096)) atol = 5e-6

    # a lost point is NaN: the flow of x p is hyperbolic, x = eᵗ
    @test hamiltonian_flow(z -> z[1] * z[2], [1.0, 1.0], 10.0)[1] ≈ exp(10) rtol = 1e-9
    @test all(isnan, hamiltonian_flow(z -> z[1] * z[2], [1.0, 1.0], 10.0; bound=100))
    @test all(isnan, hamiltonian_flow(H, [1.0, 0.0], 100.0; maxsteps=10))
    # and so are the tunes when a loop takes longer than maxtime, or the orbit
    # (which reaches |x| = 0.529) leaves the bound
    z0 = [0.5, 0.2]
    @test all(isnan, invariant_flow_tunes(M, K, z0; maxtime=0.9 * r.T[1]).tunes)
    @test all(isnan, invariant_flow_tunes(M, K, z0; bound=0.52).tunes)
    @test invariant_flow_tunes(M, K, z0; bound=0.53).tunes ≈ r.tunes atol = 1e-12
    # beyond the region of the approximate invariant the loop solve collapses to
    # the trivial loop T = 0; the method reports no result instead of a tune of 10¹⁴
    @test all(isnan, invariant_flow_tunes(f, invariant(ka, 1), [0.6, 0.0]).tunes)

    # two uncoupled McMillan maps, with one plane at a small amplitude: the sweep
    # that guesses the loops must not alias the phase of that plane
    m1, m2 = mcmillan_map(1.6, 1.0), mcmillan_map(0.4, 1.0)
    k1, k2 = mcmillan_invariant(1.6, 1.0), mcmillan_invariant(0.4, 1.0)
    Mu(z) = [m1(z[1:2]); m2(z[3:4])]
    Ku = (z -> k1((z[1], z[2])), z -> k2((z[3], z[4])))
    for zu in ([0.003, 0.0, 0.3, 0.0], [0.3, 0.0, 1e-4, 0.0])
        ru = invariant_flow_tunes(Mu, Ku, zu)
        @test ru.tunes ≈ [tune_naff(orbit(m1, zu[1:2], 4096)), tune_naff(orbit(m2, zu[3:4], 4096))] atol = 1e-9
    end
end

@testset "survival and dynamic aperture" begin
    # a rotation in the box |x|, |p| ≤ 1: the aperture along x is exactly
    # 1 / max over the turns k of max(|cos 2πνk|, |sin 2πνk|)
    ν = (sqrt(5) - 1) / 2
    s, c = sincos(2π * ν)
    R = z -> [c * z[1] + s * z[2], -s * z[1] + c * z[2]]
    nt = 200
    exact = 1 / maximum(max(abs(cos(2π * ν * k)), abs(sin(2π * ν * k))) for k in 1:nt)
    r = dynamic_aperture(R, [1, 0]; rmax=2.0, nturns=nt, bound=1.0)
    @test exact - 2.0 / 120 / 2^14 <= r <= exact
    @test survives(R, [exact * (1 - 1e-9), 0], nt; bound=1.0)
    @test !survives(R, [exact * (1 + 1e-9), 0], nt; bound=1.0)
    @test dynamic_aperture(R, [1, 0]; rmax=0.5, nturns=nt, bound=1.0) == 0.5   # none lost

    # the Hénon map: with bound = Inf only overflow is a loss
    f = henon_map(0.205)
    @test survives(f, [0.3, 0.0], 10^4)
    @test !survives(f, [0.7, 0.0], 10^4)
    @test !survives(f, [0.7, 0.0], 10^4; bound=5.0)
    da = dynamic_aperture(f, [1, 0]; rmax=1.0, nturns=2000)
    @test survives(f, [da, 0.0], 2000) && !survives(f, [da + 1.0 / 120 / 2^14, 0.0], 2000)

    # orbit with a bound: the turns before the loss, which survives then sees
    for x in (0.3, 0.64, 0.66, 0.7), b in (1.0, 5.0, Inf)
        o = orbit(f, [x, 0.0], 10^4; bound=b)
        n = size(o, 1) - 1
        @test survives(f, [x, 0.0], n; bound=b)
        @test (n == 10^4) == survives(f, [x, 0.0], 10^4; bound=b)
        n < 10^4 && @test !survives(f, [x, 0.0], n + 1; bound=b)
        @test o == orbit(f, [x, 0.0], n)                 # the same turns as without a bound
    end
    @test size(orbit(f, [0.66, 0.0], 10^4; bound=1.0), 1) == 38
    @test all(isfinite, orbit(f, [0.7, 0.0], 10^4; bound=Inf))
    @test size(orbit(f, [0.7, 0.0], 100)) == (101, 2) && any(isnan, orbit(f, [0.7, 0.0], 100))
    # the rotation leaves the box at the turn where max(|cos 2πνk|, |sin 2πνk|) is largest
    kmax = argmax(k -> max(abs(cos(2π * ν * k)), abs(sin(2π * ν * k))), 1:nt)
    @test size(orbit(R, [exact * (1 + 1e-9), 0], nt; bound=1.0), 1) == kmax
    @test size(orbit(R, [exact * (1 - 1e-9), 0], nt; bound=1.0), 1) == nt + 1
end

@testset "tunes, frequency maps and Lyapunov exponents" begin
    # tune differences modulo 1, in (-1/2, 1/2]
    @test tune_difference(0.999, 0.001) ≈ -0.002
    @test tune_difference(0.5) == 0.5 && tune_difference(-0.5) == 0.5 && tune_difference(1.5) == 0.5
    @test tune_difference([0.28, -0.39], [0.27, 0.6]) ≈ [0.01, 0.01]
    for d in -3:0.37:3
        r = tune_difference(d)
        @test -0.5 < r <= 0.5 && isapprox(d - r, round(d - r); atol=1e-12)
    end
    # the tunes of several planes
    f4 = henon_map_4d(0.282, 0.6135)
    o = orbit(f4, [0.1, 0.0, 0.1, 0.0], 2048)
    @test tune_naff(o, 1:2) == [tune_naff(o, 1), tune_naff(o, 2)] == tune_naff(o, (1, 2))
    nrm = linear_normalization(TaylorMap(f4, 4, 1))
    @test tune_naff(o, nrm, 1:2) == [tune_naff(o, nrm, 1), tune_naff(o, nrm, 2)]

    # Lyapunov exponents: a hyperbolic linear map, exactly; a rotation; the Hénon map
    A = [2.0 1.0; 1.0 1.0]
    v0 = [1.0, 1.0] / sqrt(2)
    L = lyapunov_exponent(z -> A * z, [1.0, 0.0], [20, 10, 40])
    @test L ≈ [log(norm(A^n * v0)) / n for n in (20, 10, 40)] rtol = 1e-13
    @test (40L[3] - 20L[1]) / 20 ≈ log((3 + sqrt(5)) / 2) atol = 1e-12
    @test lyapunov_exponent(z -> A * z, [1.0, 0.0], 20) == L[1]
    @test lyapunov_exponent(z -> A * z, [1.0, 0.0], 5; direction=[1, -(1 + sqrt(5)) / 2]) ≈
          -log((3 + sqrt(5)) / 2) rtol = 1e-9                            # the stable direction
    s, c = sincos(2π * 0.123)
    @test abs(lyapunov_exponent(z -> [c * z[1] + s * z[2], -s * z[1] + c * z[2]], [0.3, 0.0], 1000)) < 1e-15
    f = henon_map(0.205)
    n = 10^4
    @test lyapunov_exponent(f, [0.3, 0.0], n) < log(n) / n                # regular
    @test lyapunov_exponent(f, [0.632, 0.0], n) > 10log(n) / n            # chaotic
    @test all(isnan, lyapunov_exponent(f, [0.8, 0.0], [10, 10^4]; bound=5.0)[2:2])   # lost
    @test_throws ArgumentError lyapunov_exponent(f, [0.3, 0.0], 0)

    # frequency map: on a grid, against NAFF on the two halves of each orbit
    pts = [[x, 0.0, y, 0.0] for x in -0.4:0.2:0.4, y in 0.1:0.2:0.7]
    fm = frequency_map(f4, pts; nturns=512, bound=5.0, survival=2000)
    @test size(fm.points) == size(fm.diffusion) == (5, 4) && size(fm.tunes) == (5, 4, 2)
    @test fm.grid == ((1, 3), ([-0.4, -0.2, 0.0, 0.2, 0.4], [0.1, 0.3, 0.5, 0.7]))
    for I in CartesianIndices(pts)
        if survives(f4, pts[I], 2000; bound=5.0)
            oi = orbit(f4, pts[I], 511)
            a, b = tune_naff(oi[1:256, :], 1:2), tune_naff(oi[257:512, :], 1:2)
            @test fm.tunes[I, :] == a
            @test fm.diffusion[I] == log10(norm(tune_difference(a, b)) + 1e-16)
        else
            @test isnan(fm.diffusion[I]) && all(isnan, fm.tunes[I, :])
        end
    end
    @test count(isfinite, fm.diffusion) < length(pts)                     # some are lost
    @test fm.diffusion[3, 1] < -7                                         # (0, 0.1): regular
    @test all(t -> fm.xlims[1] < t < fm.xlims[2], filter(isfinite, fm.tunes[:, :, 1]))
    @test sprint(show, fm) == "FrequencyMap(20 starting points, $(count(isfinite, fm.diffusion)) kept, 512 turns, 2 plane(s))"
    # An invariant horizontal plane has no vertical tune.
    flat = frequency_map(f4, [[0.1, 0., 0., 0.], zeros(4)]; nturns=512)
    @test isnan(flat.tunes[1, 2]) && isfinite(flat.diffusion[1])
    @test isnan(flat.diffusion[2]) && all(isnan, flat.tunes[2, :])
    # Check every requested turn, including an odd last turn and a longer survival tail.
    step(z) = [z[1] + 1, z[2]]
    for n in (32, 33, 40)
        @test isnan(only(frequency_map(step, [zeros(2)]; nturns=min(n, 33),
                                      survival=n, bound=n-1).diffusion))
    end
    # a vector of points is no grid; one degree of freedom has no resonance lines
    @test frequency_map(f4, vec(pts); nturns=64).grid === nothing
    f1 = frequency_map(f, [[x, 0.0] for x in 0.1:0.1:0.3]; nturns=1024)
    @test size(f1.tunes) == (3, 1) && isempty(f1.lines)
    @test f1.tunes[1] ≈ tune_naff(orbit(f, [0.1, 0.0], 511)) atol = 1e-8
    @test_throws ArgumentError frequency_map(f, [[0.1, 0.0]]; nturns=16)
    @test_throws DimensionMismatch frequency_map(f, [[0.1, 0.0], [0.1, 0.0, 0.0, 0.0]])
end

@testset "eigenfunction map and its inverse" begin
    f = henon_map_4d(0.282, 0.6135)
    ka = koopman_analysis(TaylorMap(f, 4, 7))
    W = eigenfunction_map(ka)
    z = [0.13, 0.02, -0.11, 0.05]
    @test W(z) ≈ [eigenfunction(ka, j)(z) for j in 1:2] rtol = 1e-14
    @test W.tunes == linear_tunes(ka)
    # at small amplitude w is the linear normal coordinate
    @test W(1e-6 .* z) ≈ to_normal(ka.normalization, 1e-6 .* z) rtol = 1e-5
    # the stored derivatives
    J = Konda.ForwardDiff.jacobian(x -> (w = W.C * monomials(W.basis, x); [real(w); imag(w)]), z)
    mono = monomials(W.basis, z)
    @test reduce(hcat, (vcat(real(W.D[v] * mono), imag(W.D[v] * mono)) for v in 1:4)) ≈ J rtol = 1e-13

    # the inverse recovers the point, and finds others on the same torus
    p = from_eigenfunctions(W, W(z))
    @test p.converged
    @test p.point ≈ z atol = 1e-12                       # Newton stops at |W(z) - w| < tol (1 + |w|)
    @test from_eigenfunctions(W, W(z); tol=1e-15).point ≈ z atol = 1e-15
    w = sqrt.(abs2.(W(z))) .* cis.([0.5, 2.0])
    q = from_eigenfunctions(W, w)
    @test q.converged
    @test W(q.point) ≈ w rtol = 1e-12
    # failures are reported, not thrown
    @test !from_eigenfunctions(W, [NaN, 0.1]).converged
    @test !from_eigenfunctions(W, W(z); guess=zeros(4), iterations=0).converged
    @test !from_eigenfunctions(W, 0.3 .* W(z); bound=1e-3).converged
    @test_throws DimensionMismatch from_eigenfunctions(W, [0.1])
end

@testset "convergence metric" begin
    # an integrable map: the torus found from approximate eigenfunctions has the
    # exact tune (Danilov's formula), though the eigenfunction tune is 7e-4 off
    a, b = 1.6, 1.0
    M = mcmillan_map(a, b)
    ka = koopman_analysis(TaylorMap(M, 2, 9))
    z0 = [0.2, 0.0]
    exact = invariant_flow_tunes(M, mcmillan_invariant(a, b), z0).tunes[1]
    c = convergence_metric(M, ka, z0; n=33)
    @test c.metric < 1e-10
    @test c.tunes[1] ≈ exact atol = 1e-10
    @test abs(tune(ka, 1, orbit(M, z0, 64)) - exact) > 1e-4

    # the 4-D Hénon map: a regular orbit converges, with the NAFF tunes; the
    # grid size limits their accuracy
    f = henon_map_4d(0.282, 0.6135)
    W = eigenfunction_map(koopman_analysis(TaylorMap(f, 4, 7)))
    z = [0.1, 0.0, 0.1, 0.0]
    o = orbit(f, z, 16384)
    naff_tunes = [tune_naff(o, 1), tune_naff(o, 2)]
    c33 = convergence_metric(f, W, z; n=33)
    @test c33.metric < 1e-10
    @test c33.tunes ≈ naff_tunes atol = 1e-10
    c17 = convergence_metric(f, W, z)
    @test c17.metric < 1e-10
    @test c17.tunes ≈ naff_tunes atol = 1e-7
    @test c17.metric == c17.residuals[c17.iteration] == minimum(filter(isfinite, c17.residuals))
    @test convergence_metric(f, W, z; n=(17, 17)).residuals == c17.residuals
    # near the resonance νx + 6νy = 4 (|Δν| ≈ 1e-4 between half orbits) it stalls
    @test convergence_metric(f, W, [-0.205, 0.0, 0.2, 0.0]).metric > 1e-2
    # a lost orbit: no torus at all
    @test !survives(f, [0.4, 0.0, 0.4, 0.0], 10^4)
    lost = convergence_metric(f, W, [0.4, 0.0, 0.4, 0.0])
    @test lost.metric == Inf && lost.iteration == 0 && all(isnan, lost.tunes)
    @test_throws DimensionMismatch convergence_metric(f, W, z; n=(17, 17, 17))
end

@testset "fitted invariants" begin
    # the McMillan map has a polynomial invariant of degree 4, which both fits recover
    a, b = 1.6, 1.0
    M = mcmillan_map(a, b)
    K = mcmillan_invariant(a, b)
    pts = [[x, p] for x in -0.8:0.1:0.8 for p in -0.8:0.1:0.8]
    checks = [[0.3, 0.1], [0.0, 0.5], [-0.4, 0.2], [0.6, -0.3]]
    g = fit_invariant(M, MonomialBasis(2, 4), pts)
    r = [g(z) / K(z) for z in checks]                     # g is a multiple of K
    @test maximum(abs, r .- r[1]) < 1e-10
    v = g.(pts)
    @test sum(abs2, v .- sum(v) / length(v)) / length(v) ≈ 1           # unit variance over the sample
    @test maximum(abs(g(M(z)) - g(z)) for z in pts) < 1e-10
    # the symmetry mask and several turns give the same function, without odd terms
    gm = fit_invariant(M, MonomialBasis(2, 4), pts; mask=e -> iseven(sum(e)), turns=(1, 3))
    @test gm.c ≈ g.c atol = 1e-10
    @test all(iszero, gm.c[isodd.(gm.basis.degree)])
    # corrections to the quadratic part give the invariant itself
    q = PolyFunction(MonomialBasis(2, 2), [0, 0, 0, 1, -a, 1])
    h = fit_invariant(M, q, pts; degree=6)
    @test maximum(abs(h(z) - K(z)) for z in checks) < 1e-10
    # several starts share one factorisation; a weight does not change an exact solution
    h2 = fit_invariant(M, (q, 2q), pts; degree=4, weight=x -> 1 / (sum(abs2, x) + 0.04))
    @test h2 isa Tuple
    @test h2[1].c[monomial_index(h2[1].basis, [2, 2])] ≈ b
    @test h2[2].c ≈ 2 .* h2[1].c
    @test fit_invariant(M, [q], pts; degree=4) isa Vector
    # the Hénon map: corrections of degree 3 to 10 to the square-matrix invariant of order 3. Beyond
    # the island chain of 5ν = 1, where the square-matrix expansions fail, the fit follows a tracked
    # orbit more than ten times better than those of orders 3 and 9
    f = henon_map(0.205)
    I0 = approximate_invariant(koopman_analysis(TaylorMap(f, 2, 3)), 1)
    I9 = approximate_invariant(koopman_analysis(TaylorMap(f, 2, 9)), 1)
    sample = [[x, p] for x in -0.6:0.04:0.6 for p in -0.6:0.04:0.6 if survives(f, [x, p], 100; bound=1.0)]
    I1 = fit_invariant(f, I0, sample; degree=10)
    o = orbit(f, [0.45, 0.0], 2000)
    @test invariant_fluctuation(I1, o) < 0.1 * min(invariant_fluctuation(I0, o), invariant_fluctuation(I9, o))
    @test_throws ArgumentError fit_invariant(M, q, pts; degree=2)
    @test_throws DimensionMismatch fit_invariant(M, MonomialBasis(4, 2), pts)
end

@testset "invariant tori" begin
    # construction: a trigonometric polynomial is reproduced exactly
    fθ = θ -> [cos(θ[1]) + 0.2sin(2θ[1] - θ[2]), 0.5 - sin(θ[2])]
    t = InvariantTorus(fθ, [0.1, 0.2], 2)
    @test size(t.harmonics) == (2, 13)
    @test t([0.3, 1.1]) ≈ fθ([0.3, 1.1])
    @test InvariantTorus(t, 3)([2.0, -0.7]) ≈ fθ([2.0, -0.7])          # more harmonics: the same function
    @test InvariantTorus(t, [(1, 0), (0, -1)])([0.3, 1.1]) ≈ [cos(0.3), -sin(1.1)]     # a projection
    @test InvariantTorus(fθ, [0.1, 0.2], 2; mask=(c, m) -> c == 2).coefficients[1, :] == zeros(26)
    @test_throws ArgumentError InvariantTorus([1 -1], zeros(2, 4), [0.1], 1, trues(2, 4))
    # a fit of an orbit of a rotation
    ν0 = 0.1234
    R = z -> [cospi(2ν0) * z[1] + sinpi(2ν0) * z[2], -sinpi(2ν0) * z[1] + cospi(2ν0) * z[2]]
    @test InvariantTorus(orbit(R, [0.3, 0.0], 50), [ν0], 3)(0.7) ≈ [0.3cos(0.7), -0.3sin(0.7)] atol = 1e-12

    # the McMillan map: the torus through a point, from a first guess built with the eigenfunctions,
    # has the exact tune (Danilov's formula) and lies on the invariant curve
    a, b = 1.6, 1.0
    M = mcmillan_map(a, b)
    K = mcmillan_invariant(a, b)
    z0 = [0.3, 0.1]
    exact = invariant_flow_tunes(M, K, z0; rtol=1e-14).tunes[1]
    W = eigenfunction_map(koopman_analysis(TaylorMap(M, 2, 9)))
    guess = InvariantTorus(θ -> from_eigenfunctions(W, W(z0) .* cis(θ); guess=z0).point, W.tunes, 24)
    @test norm(guess(0.0) - z0) > 1e-10                    # the default anchor, guess(0), is close to z0
    s = invariant_torus(M, guess; anchor=z0)
    @test s.converged
    @test s.residual < 1e-14
    @test s.torus.tunes[1] ≈ exact atol = 1e-12
    @test s.torus(0.0) ≈ z0
    @test maximum(abs(K(s.torus(θ)) - K(z0)) for θ in 0:0.1:2π) < 1e-14
    @test torus_error(M, s.torus) < 1e-14
    @test maximum(torus_deviation(M, s.torus, 0:100:1000)) < 1e-12
    @test torus_deviation(M, s.torus, [3, 0, 2])[2] == 0
    # a torus of M²: the same curve, twice the tune
    s2 = invariant_torus(M, InvariantTorus(θ -> s.torus(θ), [2exact], 24; q=2); anchor=z0)
    @test s2.torus.tunes[1] ≈ 2exact atol = 1e-12
    # from a poor guess (a circle, at the linear tune) the iteration stalls: residual and error say so
    circle = InvariantTorus(θ -> [0.5cos(θ), -0.5sin(θ)], [acos(a / 2) / 2π], 24)
    bad = invariant_torus(M, circle)
    @test bad.residual > 1e-3
    @test torus_error(M, bad.torus) > 1e-3

    # the 4-D Hénon map: a first guess from the eigenfunctions; tunes against NAFF
    f = henon_map_4d(0.282, 0.6135)
    W4 = eigenfunction_map(koopman_analysis(TaylorMap(f, 4, 5)))
    z = [0.1, 0.0, 0.1, 0.0]
    w = W4(z)
    s4 = invariant_torus(f, InvariantTorus(θ -> from_eigenfunctions(W4, w .* cis.(θ); guess=z).point, W4.tunes, 8); anchor=z)
    @test s4.converged
    o = orbit(f, z, 16384)
    @test s4.torus.tunes ≈ [tune_naff(o, 1), tune_naff(o, 2)] atol = 1e-9
    @test torus_error(f, s4.torus) < 1e-7
    @test maximum(torus_deviation(f, s4.torus, 0:100:1000)) < 2e-6     # the tune error, over 1000 turns

    # a 1-D torus in four dimensions: McMillan in (x, pₓ), a linear map in (y, p_y), hyperbolic
    # (exponent log((3 + √5)/2) per turn) or elliptic (a rotation)
    Mh = z -> [M(z[1:2]); 2z[3] + z[4]; z[3] + z[4]]
    Me = z -> [M(z[1:2]); cos(1.0) * z[3] + sin(1.0) * z[4]; -sin(1.0) * z[3] + cos(1.0) * z[4]]
    line = InvariantTorus(θ -> [s.torus(θ); 0; 0], s.torus.tunes, 24)       # the McMillan curve, in 4-D
    @test_throws ArgumentError invariant_torus(Mh, line)                         # needs an anchor
    @test_throws ArgumentError invariant_torus(Mh, line; anchor=[2 => 0.1])      # and two conditions
    th = invariant_torus(Mh, line; anchor=[1 => 0.3, 2 => 0.1])
    @test th.converged
    @test th.torus.tunes[1] ≈ exact atol = 1e-12
    @test maximum(abs, th.torus.coefficients[3:4, :]) < 1e-15
    P = transverse_growth(Mh, th.torus, [10, 20])
    @test size(P.growth) == size(P.rates) == (2, 1)                       # one transverse degree of freedom
    @test log(P.growth[2, 1] / P.growth[1, 1]) / 10 ≈ log((3 + sqrt(5)) / 2) atol = 1e-8
    @test P.rates ≈ log.(P.growth) ./ [10, 20]
    @test_throws ArgumentError transverse_growth(Mh, th.torus, [0])
    te = invariant_torus(Me, line; anchor=[1 => 0.3, 2 => 0.1])
    @test maximum(abs, transverse_growth(Me, te.torus, [10, 100, 1000]).growth .- 1) < 1e-10
    # a 1-D torus in six dimensions has two transverse degrees of freedom, each with its own rate:
    # hyperbolic in both planes, log(2 + √3) and log((3 + √5)/2), or hyperbolic in one and elliptic in the other
    hyp(w) = [3w[1] + w[2], 2w[1] + w[2]]
    rot(w) = [cos(1.0) * w[1] + sin(1.0) * w[2], -sin(1.0) * w[1] + cos(1.0) * w[2]]
    line6 = InvariantTorus(θ -> [s.torus(θ); 0; 0; 0; 0], s.torus.tunes, 24)
    for (M6, σ) in ((z -> [Mh(z[1:4]); hyp(z[5:6])], [log(2 + sqrt(3)), log((3 + sqrt(5)) / 2)]),
                    (z -> [Mh(z[1:4]); rot(z[5:6])], [log((3 + sqrt(5)) / 2), 0.0]))
        t6 = invariant_torus(M6, line6; anchor=[1 => 0.3, 2 => 0.1])
        @test t6.converged
        g6 = transverse_growth(M6, t6.torus, [40, 80])
        @test size(g6.growth) == (2, 2)
        @test log.(g6.growth[2, :] ./ g6.growth[1, :]) ./ 40 ≈ σ atol = 1e-8
        σ[2] == 0 && @test g6.growth[:, 2] ≈ [1, 1] atol = 1e-10
    end
    # fixed tunes: the member of the family with that tune
    νf = th.torus.tunes[1] + 1e-3
    tf = invariant_torus(Mh, InvariantTorus(th.torus.harmonics, th.torus.coefficients, [νf], 1, th.torus.active);
                         anchor=[2 => 0.1], fix_tunes=true)
    @test tf.converged
    @test tf.torus.tunes == [νf]
    @test tf.torus(0.0)[2] ≈ 0.1
    @test invariant_flow_tunes(M, K, tf.torus(0.0)[1:2]; rtol=1e-14).tunes[1] ≈ νf atol = 1e-12
    @test_throws ArgumentError transverse_growth(M, s.torus, [10])        # a full torus has no transverse directions
end

@testset "Koopman subspaces: Jordan form and eigenvalue-1 invariants" begin
    f = henon_map(0.215)
    ka = koopman_analysis(TaylorMap(f, 2, 9))
    x = [0.2, 0.0]
    # eigenvalue exp(iμ): the subspace of the square-matrix method
    s = koopman_subspace(ka, 1)
    @test s.indices == ka.modes[1].indices
    @test s.W ≈ ka.modes[1].W
    jf = jordan_form(ka, 1)
    @test jf.blocks == [5]
    @test maximum(abs, jf.U * ka.K - s.lambda * exp(jf.tau) * jf.U) < 1e-12 * maximum(abs, jf.U)
    @test jf.functions[1](x) ≈ eigenfunction(ka, 1)(x)
    @test jf.functions[2](x) ≈ chain_function(ka, 1, 1)(x)
    @test -im * jf.functions[2](x) / jf.functions[1](x) ≈ phase_advance(ka, 1, x)
    # eigenvalue 1: no Jordan block, the functions are polynomial invariants
    inv = approximate_invariants(ka)
    @test inv.defect < 1e-12
    @test inv.exponents == [[1], [2], [3], [4]]
    I1 = approximate_invariant(ka, 1)
    @test I1([1e-4, 0.0]) ≈ action(ka, 1, [1e-4, 0.0]) rtol = 1e-5
    orb = orbit(f, [0.05, 0.0], 1000)
    @test invariant_fluctuation(I1, orb) < 1e-9
    @test invariant_fluctuation(I1, orbit(f, x, 1000)) < 1e-4
    # the quartic-led invariant is a function of the same torus label
    @test invariant_fluctuation(inv.functions[2], orb) < 1e-6

    # two degrees of freedom: several Jordan blocks
    g = henon_map_4d(0.205, 0.31)
    k4 = koopman_analysis(TaylorMap(g, 4, 7))
    s4 = koopman_subspace(k4, 1)
    j4 = jordan_form(k4, 1)
    @test j4.blocks == [4, 3, 2, 1]
    @test maximum(abs, j4.U * k4.K - s4.lambda * exp(j4.tau) * j4.U) < 1e-12 * maximum(abs, j4.U)
    x4 = [0.05, 0.0, 0.04, 0.0]
    @test -im * j4.functions[2](x4) / j4.functions[1](x4) ≈ phase_advance(k4, 1, x4)
    i4 = approximate_invariants(k4)
    @test i4.defect < 1e-12
    orb4 = orbit(g, x4, 1000)
    @test invariant_fluctuation(approximate_invariant(k4, 1), orb4) < 1e-4
    @test invariant_fluctuation(approximate_invariant(k4, 2), orb4) < 1e-4
    # a resonance-line subspace, and the refusal of a non-degenerate one
    @test koopman_subspace(k4, [1, -2]).n == [1, -2]
    kr = koopman_analysis(TaylorMap(henon_map(0.332), 2, 7); resonances=[[3]])
    @test_throws ArgumentError jordan_form(kr, 1)
    @test approximate_invariants(kr).defect > 1e-6
end

@testset "Selection of the eigenvalue-1 invariant" begin
    # the map of Li, Xu and Hao (arXiv:2501.07568): rotation by ν, then the kick
    # p += κx² + x³; their invariant, normalised to the quadratic part x² + p²
    ν, κ = 1 / 3 + 0.01, 0.1
    sn, cs = sincos(2π * ν)
    rk(z) = (x = cs * z[1] + sn * z[2]; p = -sn * z[1] + cs * z[2]; [x, p + κ * x^2 + x^3])
    ka = koopman_analysis(TaylorMap(rk, 2, 8))
    b = ka.map.basis
    coeffs(g, d) = [g.c[monomial_index(b, [d - k, k])] / g.c[monomial_index(b, [2, 0])] for k in 0:d]
    gr = approximate_invariant(ka, 1; select=:residual)
    gm = approximate_invariant(ka, 1; select=:minnorm)
    @test coeffs(gr, 2) ≈ [1, 0, 1] atol = 1e-12
    @test coeffs(gr, 3) ≈ [-0.277877, -0.1, 0.780012, 0] atol = 1e-6
    @test coeffs(gr, 4) ≈ [-2.822153, -1.078001, -5.549268, 0, -3.180264] atol = 1e-6
    # minimum norm: the quartic and sextic blocks are orthogonal to (x² + p²)², (x² + p²)³;
    # residual averaging adds c₆* (x² + p²)³ with the published c₆* = 0.254665
    n4, n6 = [1, 0, 2, 0, 1], [1, 0, 3, 0, 3, 0, 1]
    @test abs(coeffs(gm, 4)' * n4) < 1e-12
    @test abs(coeffs(gm, 6)' * n6) < 1e-12
    @test (coeffs(gr, 6) - coeffs(gm, 6))' * n6 / (n6' * n6) ≈ 0.254665 atol = 1e-6
    # the choices differ from degree 4 on
    @test coeffs(gm, 3) ≈ coeffs(gr, 3) rtol = 1e-12
    # only the shape of a symmetric box matters
    @test approximate_invariant(ka, 1; select=:residual, box=0.3).c ≈ gr.c rtol = 1e-10
    @test !(approximate_invariant(ka, 1; select=:residual, box=[1.0, 0.5]).c ≈ gr.c)

    # McMillan map (integrable, odd): residual averaging and the fit recover the exact
    # invariant K from the order-7 subspace; the other choices do not
    f, K = mcmillan_map(1.6, 1.0), mcmillan_invariant(1.6, 1.0)
    km = koopman_analysis(TaylorMap(f, 2, 7))
    pts = [[r * cos(t), r * sin(t)] for r in 0.05:0.05:0.5 for t in 0:0.3:6]
    xs = ([0.3, 0.1], [0.1, -0.4], [0.5, 0.2], [-0.6, 0.3])
    orb = orbit(f, [0.5, 0.0], 1000)
    for g in (approximate_invariant(km, 1; select=:residual),
              approximate_invariant(km, 1; select=:fit, M=f, points=pts))
        @test all(x -> g(x) / K(x) ≈ g(xs[1]) / K(xs[1]), xs)
        @test invariant_fluctuation(g, orb) < 1e-12
    end
    @test invariant_fluctuation(approximate_invariant(km, 1), orb) > 0.1
    @test invariant_fluctuation(approximate_invariant(km, 1; select=:minnorm), orb) > 1e-3

    # 4-D Hénon: every choice keeps Jⱼ, stays in the subspace (invariant up to the order)
    g4 = henon_map_4d(0.205, 0.31)
    k4 = koopman_analysis(TaylorMap(g4, 4, 7))
    b4 = k4.map.basis
    i4 = approximate_invariants(k4)
    x4 = [0.05, 0.0, 0.04, 0.0]
    orb4 = orbit(g4, x4, 1000)
    pts4 = [[r * cos(t) * cos(u), r * sin(t) * cos(u), r * cos(t + 1) * sin(u), r * sin(t + 1) * sin(u)]
            for r in 0.02:0.02:0.12 for t in 0:0.7:6 for u in 0.2:0.4:1.4]
    gn = approximate_invariant(k4, 2)
    F = reduce(hcat, [i4.functions[a].c for a in eachindex(i4.exponents) if sum(i4.exponents[a]) >= 2])
    quad = b4.blocks[3]
    for sel in (:minnorm, :residual, :fit)
        g = approximate_invariant(k4, 2; select=sel, box=0.12, M=g4, points=pts4)
        @test g.c[quad] ≈ gn.c[quad] rtol = 1e-12
        Δ = g.c - gn.c
        @test norm(Δ - F * (F \ Δ)) < 1e-10 * norm(Δ)
        @test maximum(abs, compose(g, k4.map).c - g.c) < 1e-10 * maximum(abs, g.c)
        @test invariant_fluctuation(g, orb4) < 1e-4
    end
    for kk in (2, 3)                    # minimum norm, degrees 4 and 6
        gmm = approximate_invariant(k4, 2; select=:minnorm)
        blk = b4.blocks[2kk+1]
        P = reduce(hcat, [i4.functions[a].c[blk] for a in eachindex(i4.exponents) if sum(i4.exponents[a]) == kk])
        @test norm(P' * gmm.c[blk]) < 1e-12 * norm(P) * norm(gmm.c[blk])
    end

    @test_throws ArgumentError approximate_invariant(k4, 1; select=:other)
    @test_throws ArgumentError approximate_invariant(k4, 1; select=:fit)
    @test_throws ArgumentError approximate_invariant(k4, 3)
    @test_throws DimensionMismatch approximate_invariant(k4, 1; select=:residual, box=[0.1, 0.1])
    @test_throws ArgumentError approximate_invariant(k4, 1; select=:residual, box=[(0.1, -0.1), 1, 1, 1])
    @test_throws ArgumentError approximate_invariant(k4, 1; select=:fit, M=x -> x .* NaN, points=pts4)
    kr = koopman_analysis(TaylorMap(henon_map(0.332), 2, 7); resonances=[[3]])
    @test_throws ArgumentError approximate_invariant(kr, 1; select=:minnorm)
end

include("plotting.jl")

if Base.find_package("TrackPad") !== nothing
    include("trackpad.jl")
else
    @info "TrackPad is not available; skipping the lattice tests"
end

end
