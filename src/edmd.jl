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

# Points as the columns of an nv × n matrix
_point_matrix(points) = reduce(hcat, [collect(Float64, x) for x in points])

# per-coordinate scale of a sample (its largest |coordinate|), used only for conditioning
_point_scale(X::Matrix{Float64}) = [(s = maximum(abs, view(X, i, :)); s > 0 ? s : 1.0) for i in axes(X, 1)]

_turn_list(turns) = (ts = sort!(unique(collect(Int, turns))); all(>(0), ts) ||
                     throw(ArgumentError("turns must be positive")); ts)

# Rows w(x)·(ψ(Mᵏ(x)) - ψ(x)) for every point x and every k in `turns`, on the monomials `cols`
# of `b` in the scaled coordinates x ./ s; also returns ψ(x) for the points.
function _change_rows(M, b::MonomialBasis, X::Matrix{Float64}, s::Vector{Float64}, cols::Vector{Int},
                      turns::Vector{Int}, weight)
    n = size(X, 2)
    D = Matrix{Float64}(undef, n * length(turns), length(cols))
    Ψ = Matrix{Float64}(undef, n, length(cols))
    row = 0
    for j in 1:n
        x = X[:, j]
        w = weight === nothing ? 1.0 : Float64(weight(x))
        m0 = monomials(b, x ./ s)[cols]
        Ψ[j, :] .= m0
        y, k = x, 0
        for t in turns
            while k < t
                y = M(y)
                k += 1
            end
            D[row+=1, :] .= w .* (monomials(b, y ./ s)[cols] .- m0)
        end
    end
    return D, Ψ
end

_monomial_mask(b::MonomialBasis, mask, i) = mask === nothing || mask(b.exps[i, :])

"""
    fit_invariant(M, basis, points; turns=1, weight=nothing, mask=nothing, rtol=1e-10)
        -> PolyFunction
    fit_invariant(M, start, points; degree, keep=2, turns=1, weight=nothing, mask=nothing)
        -> PolyFunction, or a collection of them

Fit an approximate invariant of the map `M` on sample `points` by least squares:
the polynomial `g` that changes least along the map, `Σₓ w(x)² Σₖ [g(Mᵏ(x)) - g(x)]²`
summed over the points `x` and over `k` in `turns`. It complements the
square-matrix invariants ([`approximate_invariant`](@ref)), which are expansions
about the fixed point: the fit has no small parameter, and is as good over the
whole sample as the polynomial degree allows. It needs one application of the
map per point and turn, and no long orbits. The sample should avoid the region
where particles are lost (for example points that pass [`survives`](@ref)),
since no invariant exists there.

**From a basis.** The first form fits all non-constant monomials of `basis`:
`g` has unit variance over the points, and among such functions changes least
along the map (the smallest singular value of the change, after whitening the
monomials; directions with relative singular values below `rtol` are dropped).
The constant term is zero, so `g(0) = 0`, and the sign makes the mean of `g`
over the points positive (for an action-like invariant, `g` grows away from the
fixed point).

**Corrections to a start.** The second form keeps the terms of degree up to
`keep` of the polynomial `start`, and fits all terms of degree `keep + 1` to
`degree`. With `keep = 2` and the quadratic part of a square-matrix invariant,
this is a fit whose leading term is the linear action. With a larger `keep`, it
keeps the square-matrix terms that are accurate near the fixed point and fits
only the higher ones (a hybrid). `start` may be a collection of
polynomials, which share one factorisation; the result has the same form.

Options common to both:

- `turns`: the numbers of turns over which the change is measured (an integer
  or a collection). Several help when one turn hardly moves a slow phase.
- `weight(x)`: a weight per point; for example `1 / (|x|² + a²)` makes the fit
  minimise the relative rather than the absolute change.
- `mask(e)`: which monomials (by exponent vector `e`) may be fitted; for example
  `e -> iseven(sum(e))` for a map that commutes with `z ↦ -z`.

The coordinates are scaled internally by their largest value over the sample.
This improves the conditioning, and in the first form it also makes the
truncation at `rtol` independent of the units.

# Examples

The McMillan map has the polynomial invariant `x² + p² - a x p + b x² p²`. A fit
on degree 4 recovers it; so does fitting its quartic terms to its quadratic part:

```julia-repl
julia> a, b = 1.6, 1.0; f = mcmillan_map(a, b); K = mcmillan_invariant(a, b);

julia> pts = [[x, p] for x in -0.8:0.1:0.8 for p in -0.8:0.1:0.8];

julia> g = fit_invariant(f, MonomialBasis(2, 4), pts);

julia> g([0.3, 0.1]) / K([0.3, 0.1]), g([0.0, 0.5]) / K([0.0, 0.5])    # a multiple of K
(1.85770789251548, 1.857707892515482)

julia> B = MonomialBasis(2, 2); quadratic = PolyFunction(B, [0, 0, 0, 1, -a, 1]);

julia> h = fit_invariant(f, quadratic, pts; degree=4);

julia> h.c[monomial_index(h.basis, [2, 2])]                 # b
1.0000000000000009
```
"""
function fit_invariant(M, b::MonomialBasis, points; turns=1, weight=nothing, mask=nothing,
                       rtol::Real=1e-10)
    X = _point_matrix(points)
    size(X, 1) == b.nv || throw(DimensionMismatch("points need $(b.nv) coordinates"))
    cols = [i for i in 2:b.N if _monomial_mask(b, mask, i)]
    isempty(cols) && throw(ArgumentError("no monomials to fit"))
    n = size(X, 2)
    n > length(cols) || throw(ArgumentError("need more than $(length(cols)) points, got $n"))
    s = _point_scale(X)
    D, Ψ = _change_rows(M, b, X, s, cols, _turn_list(turns), weight)
    S = svd(Ψ .- sum(Ψ; dims=1) ./ n)                          # the monomials, centred over the points
    r = count(>(rtol * S.S[1]), S.S)
    T = S.V[:, 1:r] .* transpose(sqrt(n) ./ S.S[1:r])         # Ψ T: uncorrelated functions of unit variance
    R = svd(D * T)                                            # their change along the map; the smallest
    c = T * R.V[:, end]                                       # singular value belongs to the most invariant
    μ = sum(Ψ * c) / n                                        # mean over the sample, against g(0) = 0
    μ < 0 && (c .*= -1)
    coeffs = zeros(b.N)
    for (k, i) in enumerate(cols)
        coeffs[i] = c[k] / prod(s .^ view(b.exps, i, :))
    end
    return PolyFunction(b, coeffs)
end

function fit_invariant(M, start, points; degree::Integer, keep::Integer=2, turns=1, weight=nothing,
                       mask=nothing)
    starts = start isa PolyFunction ? [start] : collect(start)
    isempty(starts) && throw(ArgumentError("no start polynomials"))
    all(p -> p isa PolyFunction && eltype(p.c) <: Real, starts) || throw(ArgumentError(
        "start must be real PolyFunctions"))
    nv = nvars(first(starts))
    all(p -> nvars(p) == nv, starts) || throw(DimensionMismatch("start polynomials need $nv variables"))
    0 <= keep < degree || throw(ArgumentError("need 0 ≤ keep < degree"))
    b = MonomialBasis(nv, degree)
    X = _point_matrix(points)
    size(X, 1) == nv || throw(DimensionMismatch("points need $nv coordinates"))
    fitted = [i for i in 1:b.N if b.degree[i] > keep && _monomial_mask(b, mask, i)]
    isempty(fitted) && throw(ArgumentError("no monomials to fit"))
    kept = collect(2:last(b.blocks[keep+1]))                  # the non-constant terms of degree ≤ keep
    s = _point_scale(X)
    D, _ = _change_rows(M, b, X, s, [kept; fitted], _turn_list(turns), weight)
    size(D, 1) >= length(fitted) || throw(ArgumentError(
        "$(size(D, 1)) equations cannot determine $(length(fitted)) coefficients: use more points"))
    Dkept, Q = D[:, 1:length(kept)], qr(D[:, length(kept)+1:end])
    scale = [prod(s .^ view(b.exps, i, :)) for i in 1:b.N]   # monomial i of x is scale[i] × that of x ./ s
    results = map(starts) do p
        c = zeros(b.N)                                        # coefficients in the scaled coordinates
        for i in 1:p.basis.N
            p.basis.degree[i] <= keep && (c[monomial_index(b, p.basis.exps[i, :])] = p.c[i])
        end
        c .*= scale
        c[fitted] = -(Q \ (Dkept * c[kept]))                  # the fitted terms cancel the change of the kept ones
        PolyFunction(b, c ./ scale)
    end
    start isa PolyFunction && return results[1]
    start isa Tuple && return Tuple(results)
    return results
end
