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
    s = [0.7 * cis(2π * 0.23456789 * k) + 0.05 * cis(2π * 0.41 * k) for k in 0:1023]
    @test naff(s) ≈ 0.23456789 atol = 1e-7
    @test naff(real.(s)) ≈ 0.23456789 atol = 1e-6
    @test naff([cis(-2π * 0.31 * k) for k in 0:511]) ≈ -0.31 atol = 1e-8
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

include("plotting.jl")

if Base.find_package("TrackPad") !== nothing
    include("trackpad.jl")
else
    @info "TrackPad is not available; skipping the lattice tests"
end

end
