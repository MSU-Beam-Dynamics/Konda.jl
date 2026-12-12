# Koopman invariant subspaces for an arbitrary eigenvalue λⁿ, and the methods
# built on them:
#
#   n = eⱼ  →  the square-matrix method of L. H. Yu (Jordan form at exp(iμⱼ))
#   n = 0   →  polynomial approximate invariants (eigenvalue 1)
#
# `koopman_analysis` uses the same subspace for n = eⱼ, but reads the phase
# advance from L = log(B/λ) directly instead of from a Jordan basis.

"""
    KoopmanSubspace

A left invariant subspace of the Koopman matrix, see [`koopman_subspace`](@ref).
Fields: `n` (mode numbers), `lambda` (the eigenvalue `λⁿ`), `indices` (the
monomials spanning the subspace), `W` (rows are the generalised eigenfunctions
in complex normal coordinates), `B` (with `W K = B W`), `min_denominator`, and
`functions` (the rows of `W` as polynomials of the original phase-space
coordinates, so that `functions ∘ M = B functions`).

# Examples

```julia-repl
julia> f = henon_map(0.215);

julia> ka = koopman_analysis(TaylorMap(f, 2, 7));

julia> s = koopman_subspace(ka, [0])            # eigenvalue 1: approximate invariants
KoopmanSubspace(n = [0], dimension 3, min denominator 0.467)

julia> I1 = s.functions[1];                     # the function led by |z₁|²

julia> x = [0.2, 0.0];

julia> abs(I1(f(x)) - I1(x))                    # changes little over one turn
8.702450233072367e-7

julia> koopman_subspace(ka, 1).indices == ka.modes[1].indices   # eigenvalue λ₁
true
```
"""
struct KoopmanSubspace
    n::Vector{Int}                     # mode numbers, one per degree of freedom
    lambda::ComplexF64                 # the eigenvalue λⁿ = Πⱼ λⱼ^nⱼ
    indices::Vector{Int}               # monomials spanning the subspace
    W::Matrix{ComplexF64}              # rows: generalised eigenfunctions in complex normal coordinates
    B::Matrix{ComplexF64}              # upper triangular, W K = B W
    min_denominator::Float64           # smallest |λᵅ - λⁿ| divided by; small → nearby resonance
    functions::Vector{PolyFunction{ComplexF64}}  # rows of W in phase-space coordinates, functions ∘ M = B functions
end

function Base.show(io::IO, s::KoopmanSubspace)
    print(io, "KoopmanSubspace(n = ", s.n, ", dimension ", length(s.indices),
          ", min denominator ", round(s.min_denominator, sigdigits=3), ")")
end

# coefficient row in complex normal coordinates → polynomial of the phase-space point
function _to_phase_space(ka::KoopmanAnalysis, row::AbstractVector)
    b = ka.map.basis
    toV = _linear_coeffs(ka.normalization.Vinv, b, ComplexF64)
    return PolyFunction(b, vec(_compose_coeffs(reshape(collect(ComplexF64, row), 1, :), toV, b,
                                               ComplexF64)))
end

# monomials whose Koopman eigenvalue is λⁿ, or that differ from mode numbers n
# by a multiple of a listed resonance
function _subspace_indices(K, modenum, n::Vector{Int}, λ, res, tol)
    return [i for i in 2:size(K, 1) if abs(K[i, i] - λ) <= tol ||
                                       _on_resonance(view(modenum, i, :) .- n, res)]
end

"""
    koopman_subspace(ka, n; tol=1e-9) -> KoopmanSubspace

The invariant subspace of the Koopman operator for the eigenvalue
`λⁿ = Πⱼ λⱼ^nⱼ`, with `n` one integer per degree of freedom. It is spanned
from the monomials whose mode numbers equal `n` (plus those kept by the
`resonances` of the analysis), completed by non-resonant terms so that the
functions `w` obey `w ∘ M = B w` up to the truncation order.

Two choices of `n` are classical methods:

- `n = eⱼ` (eigenvalue `exp(iμⱼ)`): the subspace of the square-matrix method;
  [`jordan_form`](@ref) gives its Jordan chains, and `ka.modes[j]` is the same
  subspace.
- `n = 0` (eigenvalue 1): polynomial invariants, see
  [`approximate_invariant`](@ref).

Other `n` give the eigenfunctions of harmonics and resonance lines
(`n = (1, -2)` evolves with `ν₁ - 2ν₂`).
"""
function koopman_subspace(ka::KoopmanAnalysis, n::AbstractVector{<:Integer}; tol::Real=1e-9)
    b = ka.map.basis
    nd = b.nv ÷ 2
    length(n) == nd || throw(ArgumentError("need one integer per degree of freedom"))
    nv = collect(Int, n)
    λ = prod(ka.K[2j, 2j]^nv[j] for j in 1:nd)
    D = _subspace_indices(ka.K, _mode_numbers(b), nv, λ, ka.resonances, tol)
    isempty(D) && throw(ArgumentError("no monomial with mode numbers $nv up to order $(b.order)"))
    W, B, mindenom = _invariant_subspace(ka.K, D)
    fs = [_to_phase_space(ka, view(W, a, :)) for a in axes(W, 1)]
    return KoopmanSubspace(nv, λ, D, W, B, mindenom, fs)
end

function koopman_subspace(ka::KoopmanAnalysis, j::Integer; kwargs...)
    n = zeros(Int, length(ka.modes)); n[j] = 1
    return koopman_subspace(ka, n; kwargs...)
end

# ---------------------------------------------------------------------------
# Jordan form (square-matrix method)

"""
    JordanForm

Jordan decomposition of a Koopman subspace, see [`jordan_form`](@ref). Fields:
`lambda`, `blocks` (chain lengths, longest first), `tau` (the nilpotent Jordan
matrix, ones on the superdiagonal inside each block), `P` (with
`P L = tau P`, `L = log(B/λ)`), `U = P W` (rows are the generalised left
eigenvectors of the Koopman matrix, `U K = λ exp(tau) U`) and `functions` (the
rows of `U` as polynomials of the phase-space point).

# Examples

```julia-repl
julia> ka = koopman_analysis(TaylorMap(henon_map(0.215), 2, 9));

julia> jf = jordan_form(ka, 1)                  # square-matrix method at λ₁
JordanForm(blocks [5])

julia> w0, w1 = jf.functions[1], jf.functions[2];   # head of the chain and the next

julia> x = [0.2, 0.0];

julia> -im * w1(x) / w0(x) ≈ phase_advance(ka, 1, x)
true
```
"""
struct JordanForm
    lambda::ComplexF64                 # eigenvalue of the subspace
    blocks::Vector{Int}                # Jordan chain lengths, longest first
    tau::Matrix{Float64}               # nilpotent Jordan matrix, ones on the superdiagonal of each block
    P::Matrix{ComplexF64}              # change of basis, P L = tau P with L = log(B/λ)
    U::Matrix{ComplexF64}              # U = P W: generalised left eigenvectors, U K = λ exp(tau) U
    functions::Vector{PolyFunction{ComplexF64}}  # rows of U as polynomials of the phase-space point
end

function Base.show(io::IO, jf::JordanForm)
    print(io, "JordanForm(blocks ", jf.blocks, ")")
end

function _nullspace(A::AbstractMatrix, tol)
    F = svd(A; full=true)
    smax = isempty(F.S) ? 0.0 : F.S[1]
    r = count(>(tol * max(smax, 1.0)), F.S)
    return F.V[:, r+1:end]
end

# Jordan chains of a nilpotent matrix A acting on columns. Returns the chains
# (each a vector of columns v, Av, A²v, …), longest first. `seed`, when given,
# is used as the head of the first chain if it generates a chain of maximal
# length.
function _nilpotent_chains(A::Matrix{ComplexF64}, tol::Real, seed=nothing)
    n = size(A, 1)
    powers = [Matrix{ComplexF64}(I, n, n)]
    kernels = [zeros(ComplexF64, n, 0)]
    while size(kernels[end], 2) < n
        length(powers) > n && throw(ArgumentError(
            "the matrix is not nilpotent to the tolerance $tol"))
        push!(powers, powers[end] * A)
        push!(kernels, _nullspace(powers[end], tol))
    end
    m = length(powers) - 1                         # nilpotency index
    d = [size(k, 2) for k in kernels]              # d[k+1] = dim ker A^k
    nge(k) = k > m ? 0 : d[k+1] - d[k]             # number of blocks of size ≥ k
    chains = Vector{Vector{Vector{ComplexF64}}}()
    E = zeros(ComplexF64, n, 0)                    # orthonormal span of the chain ends found
    addchain!(v, k) = begin
        ch = [powers[i+1] * v for i in 0:k-1]
        push!(chains, ch)
        e = ch[end] - E * (E' * ch[end])
        E = hcat(E, e / norm(e))
    end
    for k in m:-1:1
        need = nge(k) - nge(k + 1)
        need > 0 || continue
        if k == m && seed !== nothing && norm(powers[m] * seed) > tol * norm(seed)
            addchain!(Vector{ComplexF64}(seed), k)
            need -= 1
        end
        need > 0 || continue
        Q = kernels[k+1]
        C = powers[k] * Q                          # ends of all candidate chains of length k
        C -= E * (E' * C)
        F = qr(C, ColumnNorm())
        for c in 1:need
            addchain!(Q[:, F.p[c]], k)
        end
    end
    return chains
end

"""
    jordan_form(ka, s::KoopmanSubspace; tol=1e-8) -> JordanForm
    jordan_form(ka, j; tol=1e-8)

Jordan decomposition of the Koopman matrix on the subspace `s` (for
`jordan_form(ka, j)`, the subspace of the eigenvalue `exp(iμⱼ)`), in the form
used by the square-matrix method of L. H. Yu:

    U K = exp(iμ I + τ) U,

with `τ` the nilpotent Jordan matrix. The functions `w = U·monomials` of one
chain obey `w₀ ∘ M = e^{iμ}(w₀ + w₁ + w₂/2 + …)`, `w₁ ∘ M = e^{iμ}(w₁ + w₂ + …)`,
so `-i w₁/w₀` is the amplitude-dependent phase advance.

The first chain is the longest. For the subspace of `exp(iμⱼ)` it starts from
the function whose linear part is `zⱼ` whenever that function generates a
chain of maximal length (the generic case); it is then the chain of
[`chain_function`](@ref), and `jf.functions[1]`, `jf.functions[2]` are the
`w₀`, `w₁` of the square-matrix method.

The subspace must be degenerate (`B/λ` unipotent), so analyses with
`resonances` are not accepted. The block structure is decided from numerical
ranks with the relative tolerance `tol`, after balancing the degrees.
"""
function jordan_form(ka::KoopmanAnalysis, s::KoopmanSubspace; tol::Real=1e-8)
    nD = length(s.indices)
    maximum(abs(s.B[a, a] / s.lambda - 1) for a in 1:nD) < 1e-9 || throw(ArgumentError(
        "the subspace mixes different eigenvalues (resonances were kept): it has no single " *
        "Jordan form; diagonalise `B` instead"))
    L = _log_reduced(s.B, s.lambda)
    # balance: entries of L linking degrees d → d' scale like ρ^(d' - d)
    deg = ka.map.basis.degree[s.indices]
    rates = [abs(L[a, c])^(1 / (deg[c] - deg[a])) for a in 1:nD, c in 1:nD
             if deg[c] > deg[a] && !iszero(L[a, c])]
    ρ = isempty(rates) ? 1.0 : sort(rates)[(length(rates)+1)÷2]
    S = Diagonal([ρ^(-Float64(dg - deg[1])) for dg in deg])
    Lb = S * L / S                                  # balanced, same Jordan structure
    seed = nothing
    lin = findfirst(i -> deg[i] == 1, 1:nD)
    if lin !== nothing
        seed = zeros(ComplexF64, nD); seed[lin] = 1
    end
    # rows p with p L = (next p): columns of transpose(L)
    chains = _nilpotent_chains(Matrix{ComplexF64}(transpose(Lb)), tol, seed)
    Pb = permutedims(reduce(hcat, reduce(vcat, chains)))
    P = Pb * S
    blocks = length.(chains)
    τ = zeros(nD, nD)
    pos = 0
    for len in blocks
        for k in 1:len-1
            τ[pos+k, pos+k+1] = 1
        end
        pos += len
    end
    U = P * s.W
    fs = [_to_phase_space(ka, view(U, a, :)) for a in 1:nD]
    return JordanForm(s.lambda, blocks, τ, P, U, fs)
end

jordan_form(ka::KoopmanAnalysis, j::Integer; tol::Real=1e-8) =
    jordan_form(ka, koopman_subspace(ka, j); tol=tol)

# ---------------------------------------------------------------------------
# Eigenvalue 1: polynomial invariants

"""
    approximate_invariants(ka; tol=1e-9) -> (functions, exponents, defect)

Polynomial approximate invariants from the Koopman subspace of the eigenvalue
1. For every monomial `Πⱼ |zⱼ|^(2aⱼ)` up to the truncation order there is one
real polynomial `f` of the phase-space point, starting with that monomial,
with `f ∘ M = f` up to the truncation order. `exponents` lists the `a` of each
function, and `defect = max|B - I|` measures how far the subspace is from
being pointwise invariant: it is at rounding level away from resonances, which
means that the eigenvalue-1 subspace carries no Jordan block, in contrast to
that of `exp(iμⱼ)`.

When the analysis keeps `resonances` the functions obey `f ∘ M = B f` instead
(see [`koopman_subspace`](@ref) with `n = 0`) and `defect` is not small.

These are the order-by-order polynomial invariants of the square-matrix
literature; they differ from `|wⱼ|²/2` of [`invariant`](@ref), which is a
polynomial of twice the degree, by terms beyond the truncation order. From the
same map they are one order less accurate than `|wⱼ|²`: their relative
one-turn error grows as amplitude^(order - 1) instead of amplitude^order,
because they start at degree 2 while `wⱼ` starts at degree 1.
"""
function approximate_invariants(ka::KoopmanAnalysis; tol::Real=1e-9)
    nd = length(ka.modes)
    s = koopman_subspace(ka, zeros(Int, nd); tol=tol)
    b = ka.map.basis
    fs = [PolyFunction(b, real.(f.c)) for f in s.functions]
    expo = [[b.exps[i, 2k-1] for k in 1:nd] for i in s.indices]
    return (functions=fs, exponents=expo, defect=maximum(abs, s.B - I))
end

"""
    approximate_invariant(ka, j; select=:normal, box=1.0, M=nothing, points=nothing,
                          turns=1, weight=nothing) -> PolyFunction

The polynomial approximate invariant that starts with the linear action `Jⱼ`,
taken from the eigenvalue-1 Koopman subspace. Compare with
[`invariant`](@ref)`(ka, j) = |wⱼ|²/2`, built from the eigenvalue `exp(iμⱼ)`.

The invariant is not unique: adding any combination of the other functions of
the subspace with leading degree 4 or more ([`approximate_invariants`](@ref),
led by `Πₖ |zₖ|^(2aₖ)` with `Σₖ aₖ ≥ 2`) gives another polynomial with the same
quadratic part `Jⱼ` and `g ∘ M = g` up to the truncation order. The result is

    g = F_eⱼ / 2 + Σₐ βₐ Fₐ,

and `select` chooses the coefficients `βₐ`:

- `:normal` (default): `β = 0`, half of the function led by `|zⱼ|²`. In
  normal coordinates `g` has no other `Πₖ |zₖ|^(2aₖ)` term, so the higher
  terms average to zero on the tori of the linear map.
- `:minnorm`: the minimum-norm choice of the recursive construction of Li,
  Xu and Hao (arXiv:2501.07568), which solves the even-degree equations with
  the pseudo-inverse: at every even degree `2k`, the coefficients of `g` in
  the phase-space monomials are orthogonal (Euclidean) to those of the
  functions of the linear invariants `Π Jₖ^aₖ` with `Σ aₖ = k`. The choice
  depends on the units of the coordinates.
- `:residual`: residual averaging, the extension of the same construction.
  For `k = 2, 3, …` in turn, the `βₐ` with `Σ aₖ = k` minimise the Dirichlet
  energy `∫ |∇r|²` over the box of the leading one-turn residual `r` of `g`
  truncated at degree `2k`: the residual at degree `2k + 1`, or at `2k + 2`
  when the first does not depend on these `βₐ` (maps odd under `x → -x`).
  `box` is a half-width common to all coordinates, a vector of half-widths, or
  a vector of `(lo, hi)` pairs. The residual is homogeneous, so a symmetric box
  matters only through its shape. The `βₐ` with no residual degree within the
  truncation order stay 0.
- `:fit`: all `βₐ` together minimise `Σₓ w(x)² Σₜ [g(Mᵗ(x)) - g(x)]²` over
  the sample `points`, with the map `M` (a callable, normally the exact map)
  applied `t` times for each `t` in `turns`, as in [`fit_invariant`](@ref).
  The quadratic part stays `Jⱼ`, and the fit is confined to the subspace, so
  it keeps `g ∘ M = g` up to the truncation order. The sample should avoid
  the region where particles are lost.

The options other than `:normal` need an analysis without `resonances`.

# Examples

```julia-repl
julia> f, K = mcmillan_map(1.6, 1.0), mcmillan_invariant(1.6, 1.0);   # integrable: K ∘ f = K

julia> ka = koopman_analysis(TaylorMap(f, 2, 7));

julia> orb = orbit(f, [0.5, 0.0], 1024);

julia> invariant_fluctuation(approximate_invariant(ka, 1), orb)
0.17503309778207424

julia> invariant_fluctuation(approximate_invariant(ka, 1; select=:minnorm), orb)
0.0015329796059497874

julia> g = approximate_invariant(ka, 1; select=:residual);

julia> invariant_fluctuation(g, orb)                  # exact: g = K/1.2
2.8500655789554876e-15

julia> g([0.3, 0.1]) / K([0.3, 0.1])
0.8333333333333336

julia> pts = [[r * cos(t), r * sin(t)] for r in 0.05:0.05:0.5 for t in 0:0.3:6];

julia> invariant_fluctuation(approximate_invariant(ka, 1; select=:fit, M=f, points=pts), orb)
1.8583989107332196e-15
```
"""
function approximate_invariant(ka::KoopmanAnalysis, j::Integer; select::Symbol=:normal,
                               box=1.0, M=nothing, points=nothing, turns=1, weight=nothing)
    select in (:normal, :minnorm, :residual, :fit) || throw(ArgumentError(
        "select must be :normal, :minnorm, :residual or :fit, got :$select"))
    inv = approximate_invariants(ka)
    nd = length(ka.modes)
    1 <= j <= nd || throw(ArgumentError("j must be between 1 and $nd"))
    target = [k == j ? 1 : 0 for k in 1:nd]
    a = findfirst(==(target), inv.exponents)
    a === nothing && throw(ArgumentError("the truncation order is below 2"))
    b = ka.map.basis
    g = inv.functions[a].c ./ 2
    select === :normal && return PolyFunction(b, g)
    isempty(ka.resonances) || throw(ArgumentError(
        "select = :$select needs an analysis without resonances"))
    free = [i for i in eachindex(inv.exponents) if sum(inv.exponents[i]) >= 2]
    F = [inv.functions[i].c for i in free]           # coefficient vectors of the Fₐ
    k = [sum(inv.exponents[i]) for i in free]        # Σ aₖ: Fₐ starts at degree 2k
    if select === :minnorm
        _select_minnorm!(g, F, k, b)
    elseif select === :residual
        _select_residual!(g, F, k, ka.map, _box_limits(box, b.nv)...)
    else
        (M === nothing || points === nothing) && throw(ArgumentError(
            "select = :fit needs the map M and the sample points"))
        _select_fit!(g, F, b, M, points, turns, weight)
    end
    return PolyFunction(b, g)
end

# minimum norm: at each even degree 2k, the block of g is made orthogonal to the
# blocks of the Fₐ with Σa = k (the linear invariants of degree 2k)
function _select_minnorm!(g, F, k, b::MonomialBasis)
    for kk in sort!(unique(k))
        cols = findall(==(kk), k)
        blk = b.blocks[2kk+1]
        P = reduce(hcat, [F[c][blk] for c in cols])
        β = -(P \ g[blk])
        for (c, βc) in zip(cols, β)
            g .+= βc .* F[c]
        end
    end
    return g
end

function _box_limits(box, nv::Int)
    lims = if box isa Real
        fill((-Float64(box), Float64(box)), nv)
    else
        length(box) == nv || throw(DimensionMismatch("box needs $nv entries, got $(length(box))"))
        [l isa Real ? (-Float64(l), Float64(l)) : (Float64(l[1]), Float64(l[2])) for l in box]
    end
    all(l -> l[1] < l[2], lims) || throw(ArgumentError("box: need lo < hi in every coordinate"))
    return first.(lims), last.(lims)
end

# ∫ over the box of the monomial with exponents e
_box_integral(e, lo, hi) = prod((hi[v]^(e[v] + 1) - lo[v]^(e[v] + 1)) / (e[v] + 1) for v in eachindex(e))

# Dirichlet Gram matrix of the monomials idx over the box: G[a, b] = ∫ ∇ψₐ · ∇ψ_b
function _dirichlet_gram(b::MonomialBasis, idx, lo, hi)
    G = zeros(length(idx), length(idx))
    for (p, i) in enumerate(idx), (q, l) in enumerate(idx)
        ei, el = b.exps[i, :], b.exps[l, :]
        s = 0.0
        for v in 1:b.nv
            (ei[v] > 0 && el[v] > 0) || continue
            e = ei .+ el
            e[v] -= 2
            s += ei[v] * el[v] * _box_integral(e, lo, hi)
        end
        G[p, q] = s
    end
    return G
end

# residual averaging (Li, Xu, Hao): for k = 2, 3, …, the βₐ with Σa = k minimise the
# Dirichlet energy over the box of the leading residual of g truncated at degree 2k
function _select_residual!(g, F, k, m::TaylorMap, lo, hi)
    b = m.basis
    h = max.(abs.(lo), abs.(hi))
    scale = [prod(h .^ b.exps[i, :]) for i in 1:b.N]   # monomial sizes on the box
    for kk in sort!(unique(k))
        d = 2kk
        cols = findall(==(kk), k)
        keep = 1:last(b.blocks[d+1])
        C = zeros(1 + length(cols), b.N)
        C[1, keep] .= g[keep]
        for (r, c) in enumerate(cols)
            C[1+r, keep] .= F[c][keep]
        end
        R = _compose_coeffs(C, m.c, b, Float64)       # the truncated functions after one turn
        size_F = norm(C[2:end, :] .* scale')
        for e in d+1:b.order
            blk = b.blocks[e+1]
            Bm = permutedims(R[2:end, blk])            # residual per unit βₐ
            norm(Bm .* scale[blk]) > 1e-10 * size_F || continue
            G = _dirichlet_gram(b, blk, lo, hi)
            β = -((Bm' * G * Bm) \ (Bm' * G * R[1, blk]))
            for (c, βc) in zip(cols, β)
                g .+= βc .* F[c]
            end
            break
        end
    end
    return g
end

# joint least-squares fit of all βₐ: the change of g over the sample and turns
function _select_fit!(g, F, b::MonomialBasis, M, points, turns, weight)
    X = _point_matrix(points)
    size(X, 1) == b.nv || throw(DimensionMismatch("points need $(b.nv) coordinates"))
    ts = _turn_list(turns)
    C = hcat(g, F...)                                  # N × (1 + number of βₐ)
    D = Matrix{Float64}(undef, size(X, 2) * length(ts), size(C, 2))
    row = 0
    for x in eachcol(X)
        w = weight === nothing ? 1.0 : Float64(weight(x))
        m0 = monomials(b, x)
        y, t0 = x, 0
        for t in ts
            while t0 < t
                y = M(y)
                t0 += 1
            end
            D[row+=1, :] .= w .* (transpose(C) * (monomials(b, collect(Float64, y)) .- m0))
        end
    end
    all(isfinite, D) || throw(ArgumentError(
        "the map left the finite range from a sample point: use points that survive"))
    size(D, 1) > size(C, 2) - 1 || throw(ArgumentError(
        "need more than $(size(C, 2) - 1) sample rows, got $(size(D, 1))"))
    A = D[:, 2:end]
    s = [(c = norm(col); c > 0 ? c : 1.0) for col in eachcol(A)]
    β = -((A ./ s') \ D[:, 1]) ./ s
    for (c, βc) in zip(eachindex(F), β)
        g .+= βc .* F[c]
    end
    return g
end
