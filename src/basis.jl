# Monomial basis shared by every polynomial object in Konda.
#
# The ordering is the graded ordering of the PolySeries descriptor with the
# same (nv, order), so coefficient vectors can be exchanged with `CTPS`
# polynomials without re-indexing.

"""
    MonomialBasis(nv, order)

All monomials in `nv` variables of total degree `≤ order`, in the graded order
used by PolySeries (index 1 is the constant, indices `2:nv+1` the variables).
Bases are cached: two calls with the same arguments return the same object.

Fields of interest: `nv`, `order`, `N` (number of monomials), `exps` (`N × nv`
exponent table) and `degree`.

# Examples

```julia-repl
julia> b = MonomialBasis(2, 2)            # 1, x, p, x², x p, p²
MonomialBasis(2 variables, order 2, 6 monomials)

julia> exponents(b, 5)                    # monomial 5 is x p
2-element Vector{Int64}:
 1
 1

julia> monomial_index(b, [0, 2])          # p²
6

julia> b.blocks[3]                        # the monomials of degree 2
4:6

julia> monomials(b, [2.0, 3.0])           # all monomials at (x, p) = (2, 3)
6-element Vector{Float64}:
 1.0
 2.0
 3.0
 4.0
 6.0
 9.0
```
"""
struct MonomialBasis
    nv::Int                            # number of variables
    order::Int                         # maximum total degree
    N::Int                             # number of monomials, binomial(nv + order, nv)
    exps::Matrix{Int}                  # exponent table, size N × nv: row i is the exponents of monomial i
    degree::Vector{Int}                # total degree of each monomial (non-decreasing)
    blocks::Vector{UnitRange{Int}}     # index range of each degree, blocks[d+1]
    parent::Vector{Int}                # monomial i = monomial parent[i] * x[pvar[i]] (0 for the constant)
    pvar::Vector{Int}                  # variable that multiplies the parent to give monomial i
    children::Vector{Vector{Int}}      # monomials whose parent is i (the inverse of `parent`)
    lookup::Dict{Vector{Int},Int}      # exponent vector → monomial index
    desc::PolySeries.PSDesc            # PolySeries descriptor with the same (nv, order) and ordering
end

const _BASIS_CACHE = Dict{Tuple{Int,Int},MonomialBasis}()
const _BASIS_LOCK = ReentrantLock()

function MonomialBasis(nv::Integer, order::Integer)
    nv >= 1 || throw(ArgumentError("nv must be positive"))
    order >= 1 || throw(ArgumentError("order must be at least 1"))
    key = (Int(nv), Int(order))
    return lock(_BASIS_LOCK) do
        get!(_BASIS_CACHE, key) do
            _build_basis(key...)
        end
    end
end

function _build_basis(nv::Int, order::Int)
    desc = PolySeries.PSDesc(nv, order)
    N = desc.N
    table = desc.polymap.map
    exps = Int.(table[:, 2:end])
    degree = Int.(table[:, 1])
    issorted(degree) || error("PolySeries monomial order is not graded")
    blocks = [searchsortedfirst(degree, d):searchsortedlast(degree, d) for d in 0:order]
    lookup = Dict{Vector{Int},Int}()
    for i in 1:N
        lookup[exps[i, :]] = i
    end
    parent = zeros(Int, N)
    pvar = zeros(Int, N)
    children = [Int[] for _ in 1:N]
    for i in 2:N
        e = exps[i, :]
        v = findlast(>(0), e)
        e[v] -= 1
        parent[i] = lookup[e]
        pvar[i] = v
        push!(children[parent[i]], i)
    end
    for v in 1:nv
        e = zeros(Int, nv); e[v] = 1
        lookup[e] == v + 1 || error("unexpected PolySeries variable indexing")
    end
    return MonomialBasis(nv, order, N, exps, degree, blocks, parent, pvar, children, lookup, desc)
end

Base.show(io::IO, b::MonomialBasis) =
    print(io, "MonomialBasis(", b.nv, " variables, order ", b.order, ", ", b.N, " monomials)")

"""
    monomial_index(basis, exps) -> Int

Index of the monomial with exponent vector `exps`.
"""
function monomial_index(b::MonomialBasis, e::AbstractVector{<:Integer})
    length(e) == b.nv || throw(ArgumentError("expected $(b.nv) exponents"))
    i = get(b.lookup, collect(Int, e), 0)
    i == 0 && throw(ArgumentError("monomial $e exceeds order $(b.order)"))
    return i
end

"""
    exponents(basis, i) -> Vector{Int}

Exponent vector of monomial `i`.
"""
exponents(b::MonomialBasis, i::Integer) = b.exps[i, :]

"""
    monomials(basis, z) -> Vector

Values of all basis monomials at the point `z`.
"""
function monomials(b::MonomialBasis, z::AbstractVector{T}) where T
    length(z) == b.nv || throw(DimensionMismatch("point has $(length(z)) coordinates, basis has $(b.nv)"))
    out = Vector{T}(undef, b.N)
    out[1] = one(T)
    @inbounds for i in 2:b.N
        out[i] = out[b.parent[i]] * z[b.pvar[i]]
    end
    return out
end

# ---------------------------------------------------------------------------
# Bridge to PolySeries
# ---------------------------------------------------------------------------

function _to_ctps(c::AbstractVector, b::MonomialBasis, ::Type{T}) where T
    v = Vector{T}(undef, b.N)
    mask = UInt64(0)
    @inbounds for i in 1:b.N
        v[i] = c[i]
        iszero(v[i]) || (mask |= UInt64(1) << b.degree[i])
    end
    return PolySeries.CTPS{T}(v, b.desc, Ref(mask))
end

# row[:] += a * p, reading only the active degree blocks of p
function _add_scaled!(row::AbstractVector, a, p::PolySeries.CTPS, b::MonomialBasis)
    mask = p.degree_mask[]
    c = p.c
    for d in 0:b.order
        (mask >> d) & UInt64(1) == 0 && continue
        @inbounds for i in b.blocks[d+1]
            row[i] += a * c[i]
        end
    end
    return row
end

function _from_ctps(p::PolySeries.CTPS, b::MonomialBasis, ::Type{T}) where T
    p.desc === b.desc || throw(ArgumentError("polynomial does not belong to this basis"))
    return _add_scaled!(zeros(T, b.N), one(T), p, b)
end

# Visit the image `g^α` of every needed monomial, depth first. `visit(i, img)`
# receives the monomial index and a CTPS that is only valid during the call.
function _traverse(visit::F, b::MonomialBasis, g::Vector{PolySeries.CTPS{T}},
                   needed::AbstractVector{Bool}) where {F,T}
    length(g) == b.nv || throw(DimensionMismatch("need $(b.nv) substitution polynomials"))
    imgs = [PolySeries.CTPS(T, b.desc) for _ in 0:b.order]
    imgs[1] = PolySeries.CTPS(one(T), b.desc)
    needed[1] && visit(1, imgs[1])
    _descend(visit, b, g, needed, imgs, 1, 1)
    return nothing
end

function _descend(visit::F, b, g, needed, imgs, parent, depth) where F
    for i in b.children[parent]
        needed[i] || continue
        PolySeries.mul!(imgs[depth+1], g[b.pvar[i]], imgs[depth])
        visit(i, imgs[depth+1])
        _descend(visit, b, g, needed, imgs, i, depth + 1)
    end
    return nothing
end

# needed[i] is true when monomial i, or one of its descendants, carries a
# nonzero coefficient in some row of C.
function _needed(C::AbstractMatrix, b::MonomialBasis)
    needed = [any(!iszero, view(C, :, i)) for i in 1:b.N]
    for i in b.N:-1:2
        needed[i] && (needed[b.parent[i]] = true)
    end
    return needed
end
