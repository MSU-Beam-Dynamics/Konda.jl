# A data-driven Koopman matrix on the same monomial dictionary, so that
# trajectory data and Taylor maps can be analysed with the same tools.

"""
    edmd_matrix(basis, X, Y; triangular=true) -> Matrix

Extended dynamic mode decomposition: the least-squares Koopman matrix `K` on
the monomial `basis` from snapshot pairs, where row `i` of `Y` is the image
under the map of row `i` of `X`. The convention matches
[`koopman_matrix`](@ref): `ψᵢ(M(x)) ≈ Σⱼ K[i, j] ψⱼ(x)`.

With `triangular=true` (the default) `K` has the structure that the map
forces: when the origin is a fixed point, `ψᵢ ∘ M` contains no monomial of
lower degree than `ψᵢ`, so `K[i, j] = 0` whenever `ψⱼ` has lower degree than
`ψᵢ`, and the constant maps to itself. Each degree block of rows is then fitted
to the monomials of equal or higher degree only, and `K` is block upper
triangular like the Taylor-map matrix. The snapshots must be measured from the
fixed point. `triangular=false` fits every entry; the entries below the
diagonal blocks then come out non-zero, because they absorb part of the
truncation error.

Unlike the Taylor-map matrix, which is exact near the fixed point, the EDMD
matrix is a fit over the region covered by the data, and it needs at least as
many well-spread snapshots as there are monomials.
"""
function edmd_matrix(b::MonomialBasis, X::AbstractMatrix, Y::AbstractMatrix;
                     triangular::Bool=true)
    size(X) == size(Y) || throw(DimensionMismatch("X and Y must have the same size"))
    size(X, 2) == b.nv || throw(DimensionMismatch("snapshots must have $(b.nv) columns"))
    size(X, 1) >= b.N || throw(ArgumentError(
        "need at least $(b.N) snapshots for $(b.N) monomials, got $(size(X, 1))"))
    ΨX = reduce(vcat, (transpose(monomials(b, X[i, :])) for i in axes(X, 1)))
    ΨY = reduce(vcat, (transpose(monomials(b, Y[i, :])) for i in axes(Y, 1)))
    triangular || return Matrix(transpose(ΨX \ ΨY))
    T = promote_type(eltype(ΨX), eltype(ΨY))
    K = zeros(T, b.N, b.N)
    K[1, 1] = 1                                  # the constant is invariant
    for rows in b.blocks[2:end]                  # the monomials of one degree ≥ 1
        cols = first(rows):b.N                   # … and those of equal or higher degree
        K[rows, cols] = transpose(ΨX[:, cols] \ ΨY[:, rows])
    end
    return K
end
