# Linear normalisation: complex eigen-coordinates of a stable symplectic matrix.

"""
    LinearNormalization

Complex normal coordinates of the linear part of a map with `n` degrees of
freedom. For a real phase-space point `x = (x₁, p₁, …, xₙ, pₙ)`,

    u = Vinv * x,   u[2j-1] = zⱼ,   u[2j] = conj(zⱼ),

where the linear map multiplies `zⱼ` by `lambda[j] = exp(2πi tunes[j])`. The
normalisation is `|zⱼ|² = 2Jⱼ` with `Jⱼ` the linear action, and for an
uncoupled plane `zⱼ = x̂ - i p̂` in Courant–Snyder normalised coordinates.
`tunes` are fractional and signed, in `(-1/2, 1/2]`.

# Examples

```julia-repl
julia> n = linear_normalization(TaylorMap(henon_map(0.215), 2, 3))
LinearNormalization(tunes = [0.215])

julia> z = to_normal(n, [0.1, 0.05])      # z₁ = x̂ - i p̂
1-element Vector{ComplexF64}:
 0.1 - 0.05im

julia> abs2(z[1]) / 2                     # linear action J₁
0.006250000000000001

julia> from_normal(n, z)                  # back to (x, p)
2-element Vector{Float64}:
 0.1
 0.05
```
"""
struct LinearNormalization
    V::Matrix{ComplexF64}              # x = V u: normal coordinates → phase space (eigenvectors as columns)
    Vinv::Matrix{ComplexF64}           # u = Vinv x: phase space → (z₁, z̄₁, z₂, z̄₂, …)
    lambda::Vector{ComplexF64}         # eigenvalue exp(2πi νⱼ) that multiplies zⱼ
    tunes::Vector{Float64}             # linear tunes νⱼ, in (-1/2, 1/2]
end

function Base.show(io::IO, n::LinearNormalization)
    print(io, "LinearNormalization(tunes = ", n.tunes, ")")
end

function _symplectic_form(n::Int)
    S = zeros(Float64, n, n)
    for k in 1:2:n
        S[k, k+1] = 1
        S[k+1, k] = -1
    end
    return S
end

"""
    linear_normalization(J; tol=1e-8) -> LinearNormalization
    linear_normalization(m::TaylorMap; tol=1e-8)

Normalise the stable symplectic matrix `J` (or the linear part of `m`), with
phase-space coordinates ordered `(x₁, p₁, x₂, p₂, …)`. Modes are assigned to the
plane they project on most strongly. Equal tunes are handled; the choice of
modes inside a degenerate eigenspace is then not unique. Throws for a linearly
unstable matrix or an eigenvalue `±1` (integer or half-integer tune).
"""
function linear_normalization(J::AbstractMatrix{<:Real}; tol::Real=1e-8)
    n = size(J, 1)
    (size(J, 2) == n && iseven(n)) ||
        throw(ArgumentError("the linear part must be a square matrix of even size"))
    S = _symplectic_form(n)
    E = eigen(Matrix{Float64}(transpose(J)))
    vals, vecs = E.values, E.vectors
    all(λ -> abs(abs(λ) - 1) < 1e-6, vals) || throw(ArgumentError(
        "the linear part is not stable: eigenvalue moduli are $(abs.(vals))"))
    rows = Vector{Vector{ComplexF64}}()
    lams = ComplexF64[]
    used = falses(n)
    for i in 1:n
        used[i] && continue
        idx = [k for k in i:n if !used[k] && abs(vals[k] - vals[i]) < tol]
        used[idx] .= true
        abs(imag(vals[i])) < tol && throw(ArgumentError(
            "eigenvalue $(vals[i]) is real: the tune is on an integer or half-integer resonance"))
        L = vecs[:, idx]
        # Hermitian form whose sign separates z-type from conj(z)-type vectors
        G = Hermitian((transpose(L) * S * conj(L)) / 2im)
        F = eigen(G)
        for (g, q) in zip(F.values, eachcol(F.vectors))
            g > 0 || continue
            push!(rows, (L * conj(q)) / sqrt(g))
            push!(lams, vals[i])
        end
    end
    nd = n ÷ 2
    length(rows) == nd || throw(ArgumentError(
        "found $(length(rows)) normal modes for $nd degrees of freedom; is the matrix symplectic?"))
    # assign each mode to the plane it projects on most strongly
    weight = [abs2(rows[m][2k-1]) + abs2(rows[m][2k]) for m in 1:nd, k in 1:nd]
    mode_of_plane = zeros(Int, nd)
    for _ in 1:nd
        m, k = Tuple(argmax(weight))
        mode_of_plane[k] = m
        weight[m, :] .= -1
        weight[:, k] .= -1
    end
    Vinv = zeros(ComplexF64, n, n)
    lambda = zeros(ComplexF64, nd)
    for k in 1:nd
        ℓ = rows[mode_of_plane[k]]
        ref = ℓ[2k-1]
        abs(ref) > 1e-12 * norm(ℓ) && (ℓ = ℓ * (abs(ref) / ref))
        Vinv[2k-1, :] = ℓ
        Vinv[2k, :] = conj(ℓ)
        lambda[k] = lams[mode_of_plane[k]]
    end
    return LinearNormalization(inv(Vinv), Vinv, lambda, angle.(lambda) ./ (2π))
end

function linear_normalization(m::TaylorMap{<:Real}; tol::Real=1e-8)
    return linear_normalization(linear_part(m); tol=tol)
end

"""
    linear_tunes(x)

Fractional linear tunes of a normalisation, Koopman analysis or normal form.
"""
linear_tunes(n::LinearNormalization) = n.tunes

"""
    to_normal(n::LinearNormalization, x) -> Vector

The complex linear normal coordinates `zⱼ` (one per degree of freedom) of the
phase-space point `x`.
"""
to_normal(n::LinearNormalization, x::AbstractVector) = (n.Vinv*x)[1:2:end]

"""
    from_normal(n::LinearNormalization, z) -> Vector{Float64}

The real phase-space point with linear normal coordinates `z`.
"""
function from_normal(n::LinearNormalization, z::AbstractVector)
    u = zeros(ComplexF64, 2 * length(z))
    u[1:2:end] .= z
    u[2:2:end] .= conj.(z)
    return real.(n.V * u)
end

# eigenvalue of each complex coordinate u[c], and its mode-number vector
_component_lambda(n::LinearNormalization, c::Int) =
    isodd(c) ? n.lambda[(c+1)÷2] : conj(n.lambda[c÷2])

# mode numbers nₖ = α[2k-1] - α[2k] of every monomial: λ^α = exp(i Σ nₖ μₖ)
function _mode_numbers(b::MonomialBasis)
    nd = b.nv ÷ 2
    return [b.exps[i, 2k-1] - b.exps[i, 2k] for i in 1:b.N, k in 1:nd]
end

# is `v` a nonzero integer multiple of one of the resonance vectors?
function _on_resonance(v::AbstractVector{<:Integer}, resonances)
    for r in resonances
        length(r) == length(v) || throw(ArgumentError(
            "resonance $r must have one integer per degree of freedom"))
        rr = sum(abs2, r)
        rr == 0 && continue
        q, rem = divrem(dot(v, r), rr)
        (rem == 0 && q != 0 && all(v[k] == q * r[k] for k in eachindex(v))) && return true
    end
    return false
end
