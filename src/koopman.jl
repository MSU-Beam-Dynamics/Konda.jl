# Koopman operator of a Taylor map on the monomial basis, and its
# (generalised) eigenfunctions.

"""
    koopman_matrix(m::TaylorMap) -> Matrix

Matrix `K` of the Koopman operator `(U f)(z) = f(M(z))` on the monomial basis,
truncated at the order of the map:

    (zᵅ⁽ⁱ⁾ ∘ M)(z) = Σⱼ K[i, j] zᵅ⁽ʲ⁾   (mod degree > order).

An observable with coefficient row vector `c` is mapped to `c * K`, so Koopman
eigenfunctions are *left* eigenvectors of `K`. When `M` has no constant part
the truncation is exact as a quotient: `K` is block upper triangular in the
degree, and it is upper triangular when the linear part of `M` is diagonal.
"""
function koopman_matrix(m::TaylorMap{T}) where T
    b = m.basis
    g = [_to_ctps(view(m.c, k, :), b, T) for k in 1:b.nv]
    K = zeros(T, b.N, b.N)
    _traverse(b, g, trues(b.N)) do i, img
        _add_scaled!(view(K, i, :), one(T), img, b)
    end
    return K
end

"""
    KoopmanMode

The Koopman invariant subspace attached to one degree of freedom. With `w` the
vector of the generalised eigenfunctions (rows of `W`, in the complex linear
normal coordinates), the one-turn map acts as `w ∘ M = B w`, where `B` is upper
triangular with the (near-)degenerate eigenvalues on its diagonal, and
`L = log(B / lambda)`.

Fields: `plane`, `lambda`, `tune0`, `indices` (the monomials spanning the
subspace), `pivot` (the row of `W` that starts with the linear coordinate
`zⱼ`), `W`, `B`, `L`, `min_denominator` (the smallest `|λᵅ - λⱼ|` divided by
in the construction; small values signal a nearby resonance that should be
added to `resonances`), and the polynomials `w` and `p` in the original
phase-space coordinates, from which the phase advance is `-i p/w`.

# Examples

```julia-repl
julia> f = henon_map(0.215);

julia> ka = koopman_analysis(TaylorMap(f, 2, 9));

julia> mode = ka.modes[1]
KoopmanMode(plane 1, tune 0.215, subspace dimension 5, min denominator 0.406)

julia> x = [0.2, 0.0];

julia> abs(mode.w(f(x))) - abs(mode.w(x))           # |w| is nearly invariant over one turn
1.1183150552818155e-7

julia> -im * mode.p(x) / mode.w(x) == phase_advance(ka, 1, x)
true
```
"""
struct KoopmanMode
    plane::Int                         # degree of freedom j of this mode
    lambda::ComplexF64                 # linear eigenvalue λⱼ = exp(2πi νⱼ)
    tune0::Float64                     # linear tune νⱼ
    indices::Vector{Int}               # monomials spanning the subspace (eigenvalue at or near λⱼ)
    pivot::Int                         # row of W whose function starts with zⱼ
    W::Matrix{ComplexF64}              # generalised eigenfunctions, length(indices) × N, W[:, indices] = I
    B::Matrix{ComplexF64}              # upper triangular, W K = B W
    L::Matrix{ComplexF64}              # log(B / lambda), upper triangular
    min_denominator::Float64           # smallest |λᵅ - λⱼ| divided by; small → nearby resonance
    w::PolyFunction{ComplexF64}        # eigenfunction wⱼ (row `pivot` of W) in phase-space coordinates
    p::PolyFunction{ComplexF64}        # (L w)ⱼ in phase-space coordinates; phase advance -i p/w
end

function Base.show(io::IO, m::KoopmanMode)
    print(io, "KoopmanMode(plane ", m.plane, ", tune ", round(m.tune0, digits=6),
          ", subspace dimension ", length(m.indices),
          ", min denominator ", round(m.min_denominator, sigdigits=3), ")")
end

"""
    KoopmanAnalysis

Result of [`koopman_analysis`](@ref). Fields: `map` (the real Taylor map),
`normalization`, `G` (the map in complex linear normal coordinates), `K` (its
Koopman matrix) and `modes` (one [`KoopmanMode`](@ref) per degree of freedom).

# Examples

```julia-repl
julia> f = henon_map(0.215);

julia> ka = koopman_analysis(TaylorMap(f, 2, 9))
KoopmanAnalysis(2 variables, order 9, linear tunes [0.215])

julia> x = [0.2, 0.0];

julia> tune(ka, 1, x)                     # amplitude-dependent tune at x
0.21363140475881565

julia> tune_naff(orbit(f, x, 4096))       # compare with tracking
0.21363133248231989

julia> action(ka, 1, x)                   # |w₁|²/2
0.020924147335437935

julia> size(ka.K)                         # Koopman matrix on the 55 monomials
(55, 55)
```
"""
struct KoopmanAnalysis{T<:Real}
    map::TaylorMap{T}                  # the real Taylor map that was analysed
    normalization::LinearNormalization # complex normal coordinates of its linear part
    G::TaylorMap{ComplexF64}           # the same map in (z₁, z̄₁, z₂, z̄₂, …)
    K::Matrix{ComplexF64}              # Koopman matrix of G, N × N, upper triangular
    modes::Vector{KoopmanMode}         # one mode per degree of freedom
    resonances::Vector{Vector{Int}}    # resonance vectors r (r · ν ≈ integer) kept in the subspaces
end

function Base.show(io::IO, ka::KoopmanAnalysis)
    print(io, "KoopmanAnalysis(", nvars(ka.map), " variables, order ", order(ka.map),
          ", linear tunes ", round.(ka.normalization.tunes, digits=6), ")")
end

linear_tunes(ka::KoopmanAnalysis) = ka.normalization.tunes

# The map in complex linear normal coordinates, with an exactly diagonal linear
# part so that its Koopman matrix is exactly upper triangular.
function _normal_coordinates_map(m::TaylorMap{<:Real}, nrm::LinearNormalization)
    b = m.basis
    scale = max(maximum(abs, linear_part(m)), 1.0)
    maximum(abs, constant_part(m)) <= 1e-9 * scale || throw(ArgumentError(
        "the map has constant part $(constant_part(m)): expand it about its fixed point " *
        "(see the `center` keyword of TaylorMap)"))
    G = change_coordinates(m, nrm.V, nrm.Vinv)
    G.c[:, 1] .= 0
    G.c[:, 2:b.nv+1] .= 0
    for c in 1:b.nv
        G.c[c, c+1] = _component_lambda(nrm, c)
    end
    return G
end

# Left invariant subspace of the upper triangular K spanned from the monomials D:
# W K = B W with W[:, D] = I and B upper triangular.
function _invariant_subspace(K::Matrix{ComplexF64}, D::Vector{Int})
    N = size(K, 1)
    nD = length(D)
    pos = zeros(Int, N)
    pos[D] .= 1:nD
    W = zeros(ComplexF64, nD, N)
    B = zeros(ComplexF64, nD, nD)
    mindenom = Inf
    for a in nD:-1:1
        d = D[a]
        W[a, d] = 1
        B[a, a] = K[d, d]
        for j in d+1:N
            r = zero(ComplexF64)
            @inbounds for k in d:j-1
                r += W[a, k] * K[k, j]
            end
            c = pos[j]
            if c > 0
                B[a, c] = r
            else
                s = zero(ComplexF64)
                @inbounds for bb in a+1:nD
                    D[bb] < j || break
                    s += B[a, bb] * W[bb, j]
                end
                num = s - r
                if !iszero(num)
                    den = K[j, j] - K[d, d]
                    mindenom = min(mindenom, abs(den))
                    W[a, j] = num / den
                end
            end
        end
    end
    return W, B, mindenom
end

# log(B / λ): an exact finite series when B/λ is unipotent
function _log_reduced(B::Matrix{ComplexF64}, λ::ComplexF64)
    n = size(B, 1)
    T = B / λ - I
    if all(abs(T[i, i]) < 1e-12 for i in 1:n)
        for i in 1:n
            T[i, i] = 0
        end
        L = zeros(ComplexF64, n, n)
        P = Matrix{ComplexF64}(I, n, n)
        for k in 1:n
            P = P * T
            iszero(P) && break
            L += ((-1)^(k + 1) / k) * P
        end
        return L
    end
    return Matrix{ComplexF64}(log(B / λ))
end

"""
    koopman_analysis(m::TaylorMap; order=order(m), resonances=[], tol=1e-9,
                     normalization=linear_normalization(m))

Koopman eigenfunction analysis of the real map `m` about its fixed point at
the origin, with phase-space coordinates ordered `(x₁, p₁, x₂, p₂, …)`.

For every degree of freedom `j` the monomials whose Koopman eigenvalue `λᵅ`
coincides with `λⱼ = exp(2πi νⱼ)` (within `tol`) span a degenerate subspace;
the generalised left eigenvectors of the Koopman matrix on it are polynomials
`w` with `w ∘ M = B w`. The leading one, [`eigenfunction`](@ref), is an
approximate action-angle variable `wⱼ ≈ √(2Jⱼ) exp(iθⱼ)`: `|wⱼ|` is an
approximate invariant and its phase advances by `2πνⱼ + φⱼ(x)` per turn, which
gives the amplitude-dependent tune ([`tunes`](@ref)).

`resonances` lists integer vectors `r` (one entry per degree of freedom) with
`r · ν` close to an integer. Monomials that differ from `zⱼ` by a multiple of
such a vector are included in the subspace instead of being divided by a small
denominator. The functions `w` then still obey the linear law `w ∘ M = B w`,
which describes the resonant motion, but `|wⱼ|` alone is no longer invariant.
`order` may lower the truncation order of `m`.
"""
function koopman_analysis(m::TaylorMap{T}; order::Integer=m.basis.order,
                          resonances=Vector{Int}[], tol::Real=1e-9,
                          normalization::LinearNormalization=linear_normalization(m)) where {T<:Real}
    iseven(nvars(m)) || throw(ArgumentError("the map must have an even number of variables"))
    order == m.basis.order || (m = restrict(m, 1:nvars(m); order=order))
    b = m.basis
    nd = b.nv ÷ 2
    res = [collect(Int, r) for r in resonances]
    G = _normal_coordinates_map(m, normalization)
    K = koopman_matrix(G)
    modenum = _mode_numbers(b)
    toV = _linear_coeffs(normalization.Vinv, b, ComplexF64)
    tox(row) = PolyFunction(b, vec(_compose_coeffs(reshape(row, 1, :), toV, b, ComplexF64)))
    modes = KoopmanMode[]
    for j in 1:nd
        t = 2j                       # index of the monomial u[2j-1] = zⱼ
        λ = K[t, t]
        ej = zeros(Int, nd); ej[j] = 1
        D = _subspace_indices(K, modenum, ej, λ, res, tol)
        W, B, mindenom = _invariant_subspace(K, D)
        L = _log_reduced(B, λ)
        pivot = findfirst(==(t), D)
        w = tox(W[pivot, :])
        p = tox(vec(transpose(L[pivot, :]) * W))
        push!(modes, KoopmanMode(j, λ, normalization.tunes[j], D, pivot, W, B, L, mindenom, w, p))
    end
    return KoopmanAnalysis{T}(m, normalization, G, K, modes, res)
end

"""
    eigenfunction(ka, j) -> PolyFunction

The leading Koopman eigenfunction `wⱼ(x)` of degree of freedom `j`, as a
complex polynomial of the real phase-space coordinates. To lowest order it is
the linear normal coordinate `zⱼ`; `|wⱼ|²/2` is the approximate action.
"""
eigenfunction(ka::KoopmanAnalysis, j::Integer) = ka.modes[j].w

"""
    chain_function(ka, j, k) -> PolyFunction

The `k`-th function of the Jordan chain of mode `j`: `w⁽ᵏ⁾ = (Lᵏ w)` with
`L = log(B/λⱼ)`, so that after `n` turns `wⱼ ∘ Mⁿ = λⱼⁿ Σₖ nᵏ w⁽ᵏ⁾ / k!`.
`k = 0` is the eigenfunction and `w⁽¹⁾/w⁽⁰⁾ = iφⱼ`. The ratios
`w⁽ᵏ⁾/w⁽⁰⁾ ≈ (iφⱼ)ᵏ` measure how coherent the approximate invariant torus is.
"""
function chain_function(ka::KoopmanAnalysis, j::Integer, k::Integer)
    k >= 0 || throw(ArgumentError("k must be non-negative"))
    mode = ka.modes[j]
    b = ka.map.basis
    row = vec(transpose((mode.L^k)[mode.pivot, :]) * mode.W)
    toV = _linear_coeffs(ka.normalization.Vinv, b, ComplexF64)
    return PolyFunction(b, vec(_compose_coeffs(reshape(row, 1, :), toV, b, ComplexF64)))
end

"""
    phase_advance(ka, j, x) -> ComplexF64

Complex nonlinear phase advance `φⱼ(x)` per turn in excess of the linear one:
`wⱼ(M(x)) ≈ exp(2πi νⱼ + i φⱼ(x)) wⱼ(x)`. The real part is the tune shift
times `2π`; the imaginary part measures the local violation of invariance and
vanishes on an exact invariant torus.
"""
function phase_advance(ka::KoopmanAnalysis, j::Integer, x::AbstractVector)
    mode = ka.modes[j]
    return -im * mode.p(x) / mode.w(x)
end

"""
    tune(ka, j, x) -> Float64
    tunes(ka, x) -> Vector{Float64}

Amplitude-dependent fractional tune(s) at the phase-space point `x`. Passing a
matrix whose rows are points of one orbit (see [`orbit`](@ref)) returns the
average over the orbit, which removes most of the residual phase dependence.
"""
tune(ka::KoopmanAnalysis, j::Integer, x::AbstractVector) =
    ka.modes[j].tune0 + real(phase_advance(ka, j, x)) / (2π)

function tune(ka::KoopmanAnalysis, j::Integer, orbit::AbstractMatrix)
    return sum(tune(ka, j, view(orbit, i, :)) for i in axes(orbit, 1)) / size(orbit, 1)
end

tunes(ka::KoopmanAnalysis, x::AbstractVecOrMat) = [tune(ka, j, x) for j in eachindex(ka.modes)]

"""
    action(ka, j, x) -> Float64
    actions(ka, x) -> Vector{Float64}

Approximate nonlinear action `|wⱼ(x)|²/2`. It reduces to the linear
(Courant–Snyder) action at small amplitude.
"""
action(ka::KoopmanAnalysis, j::Integer, x::AbstractVector) = abs2(ka.modes[j].w(x)) / 2
actions(ka::KoopmanAnalysis, x::AbstractVector) = [action(ka, j, x) for j in eachindex(ka.modes)]

"""
    invariant(ka, j) -> Function

The approximate invariant `x ↦ |wⱼ(x)|²/2` as a real function of the
phase-space point. It is differentiable with ForwardDiff, so it can generate a
Hamiltonian flow for [`invariant_flow_tunes`](@ref).
"""
function invariant(ka::KoopmanAnalysis, j::Integer)
    w = ka.modes[j].w
    return x -> abs2(w(x)) / 2
end

"""
    koopman_residual(ka, j) -> Float64

Algebraic check of mode `j`: the largest entry of `W K - B W` relative to the
largest entry of `B W`. It is at rounding level for a healthy analysis.
"""
function koopman_residual(ka::KoopmanAnalysis, j::Integer)
    mode = ka.modes[j]
    BW = mode.B * mode.W
    return maximum(abs, mode.W * ka.K - BW) / maximum(abs, BW)
end

"""
    EigenfunctionMap

The leading Koopman eigenfunctions of all degrees of freedom as one map
`z ↦ w(z) = (w₁(z), …, wₙ(z))` from the real phase space to `ℂⁿ`, built by
[`eigenfunction_map`](@ref). `W(z)` evaluates it; [`from_eigenfunctions`](@ref)
inverts it. In these variables an invariant torus is `|wⱼ| = const`, with the
angles `arg wⱼ`.

# Examples

```julia-repl
julia> ka = koopman_analysis(TaylorMap(henon_map_4d(0.282, 0.6135), 4, 7));

julia> W = eigenfunction_map(ka)
EigenfunctionMap(2 degrees of freedom, order 7)

julia> z = [0.1, 0.0, 0.1, 0.0];

julia> W(z) ≈ [eigenfunction(ka, 1)(z), eigenfunction(ka, 2)(z)]
true
```
"""
struct EigenfunctionMap
    basis::MonomialBasis               # monomials of the real phase-space coordinates
    C::Matrix{ComplexF64}              # w = C * monomials(basis, z), one row per degree of freedom
    D::Vector{Matrix{ComplexF64}}      # ∂w/∂z_v = D[v] * monomials(basis, z), one matrix per coordinate v
    L::Matrix{Float64}                 # linear part of (Re w; Im w), square: the first guess of the inverse
    tunes::Vector{Float64}             # linear tunes νⱼ
end

function Base.show(io::IO, W::EigenfunctionMap)
    print(io, "EigenfunctionMap(", size(W.C, 1), " degree", size(W.C, 1) == 1 ? "" : "s",
          " of freedom, order ", W.basis.order, ")")
end

(W::EigenfunctionMap)(z::AbstractVector) = W.C * monomials(W.basis, z)

"""
    eigenfunction_map(ka) -> EigenfunctionMap

The leading eigenfunctions [`eigenfunction`](@ref)`(ka, j)` of every degree of
freedom of the analysis `ka`, together with their derivatives, as one callable
map `W` with `W(z) = (w₁(z), …, wₙ(z))`. It is the nonlinear counterpart of
[`to_normal`](@ref), to which it reduces at small amplitude, and is inverted by
[`from_eigenfunctions`](@ref).

See [`EigenfunctionMap`](@ref) for an example.
"""
function eigenfunction_map(ka::KoopmanAnalysis)
    b = ka.modes[1].w.basis
    nv, nd = b.nv, length(ka.modes)
    C = Matrix{ComplexF64}(undef, nd, b.N)
    for (j, m) in enumerate(ka.modes)
        C[j, :] = m.w.c
    end
    D = [zeros(ComplexF64, nd, b.N) for _ in 1:nv]
    e = zeros(Int, nv)
    for i in 1:b.N, v in 1:nv
        b.exps[i, v] == 0 && continue
        e .= view(b.exps, i, :)
        e[v] -= 1
        D[v][:, monomial_index(b, e)] .+= b.exps[i, v] .* view(C, :, i)
    end
    lin = [monomial_index(b, [k == v ? 1 : 0 for k in 1:nv]) for v in 1:nv]
    L = [real(C[:, lin]); imag(C[:, lin])]
    return EigenfunctionMap(b, C, D, L, [m.tune0 for m in ka.modes])
end

"""
    from_eigenfunctions(W, w; guess=nothing, iterations=12, tol=1e-12, bound=Inf)
        -> (point, converged)

The real phase-space point `z` with `W(z) = w`, for an
[`EigenfunctionMap`](@ref) `W` and a complex vector `w` (one entry per degree
of freedom), by Newton's method on the real and imaginary parts. The first
guess is `guess`, or by default the solution of the linear part of `W`; a
nearby point already solved for is the better guess when stepping along a
curve or a torus.

Newton stops when `|W(z) - w| < tol (1 + |w|)` (`converged = true`), after
`iterations` steps, or when `z` leaves the finite numbers or the box
`maximum(abs, z) < bound` (`converged = false`). `point` is the last iterate.
`W` is a polynomial, so it need not be one-to-one far from the origin: a point
can converge to a solution other than the one meant, and `W(z0) = w` does not
guarantee that `z0` is found again.

# Examples

```julia-repl
julia> ka = koopman_analysis(TaylorMap(henon_map_4d(0.282, 0.6135), 4, 7));

julia> W = eigenfunction_map(ka);

julia> z0 = [0.2, 0.0, 0.1, 0.0];

julia> z, converged = from_eigenfunctions(W, W(z0))
(point = [0.19999999999999996, -2.2299813859508706e-17, 0.10000000000000005, 1.2696279911564224e-18], converged = true)

julia> J = abs2.(W(z0)) ./ 2;            # a point with the same actions, other angles

julia> from_eigenfunctions(W, sqrt.(2J) .* cis.([0.5, 2.0])).converged
true
```
"""
function from_eigenfunctions(W::EigenfunctionMap, w::AbstractVector; guess=nothing,
                             iterations::Integer=12, tol::Real=1e-12, bound::Real=Inf)
    nd, nv = size(W.C, 1), W.basis.nv
    length(w) == nd || throw(DimensionMismatch("w must have $nd entries, one per degree of freedom"))
    z = guess === nothing ? W.L \ [real(w); imag(w)] : collect(Float64, guess)
    length(z) == nv || throw(DimensionMismatch("guess must have $nv coordinates"))
    (all(isfinite, w) && all(isfinite, z)) || return (point=z, converged=false)
    scale = tol * (1 + norm(w))
    J = zeros(nv, nv)
    for k in 0:iterations
        mono = monomials(W.basis, z)
        r = W.C * mono - w
        norm(r) < scale && return (point=z, converged=true)
        k == iterations && break
        for v in 1:nv
            d = W.D[v] * mono
            J[1:nd, v] .= real.(d)
            J[nd+1:nv, v] .= imag.(d)
        end
        F = lu!(J; check=false)
        issuccess(F) || break
        z = z - F \ [real(r); imag(r)]
        (all(isfinite, z) && maximum(abs, z) < bound) || break
    end
    return (point=z, converged=false)
end
