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
    approximate_invariant(ka, j) -> PolyFunction

The polynomial approximate invariant that starts with the linear action `Jⱼ`:
half of the eigenvalue-1 Koopman function led by `|zⱼ|²`. Compare with
[`invariant`](@ref)`(ka, j) = |wⱼ|²/2`, built from the eigenvalue `exp(iμⱼ)`.
"""
function approximate_invariant(ka::KoopmanAnalysis, j::Integer)
    inv = approximate_invariants(ka)
    nd = length(ka.modes)
    target = [k == j ? 1 : 0 for k in 1:nd]
    a = findfirst(==(target), inv.exponents)
    a === nothing && throw(ArgumentError("the truncation order is below 2"))
    f = inv.functions[a]
    return PolyFunction(f.basis, f.c ./ 2)
end
