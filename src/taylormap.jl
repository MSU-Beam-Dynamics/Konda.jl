# Polynomial observables and truncated Taylor maps.

"""
    PolyFunction(basis, coefficients)

A scalar polynomial observable `f(z) = Σ cᵢ zᵅ⁽ⁱ⁾`. Call it like a function:
`f(z)`. Evaluation is generic, so it accepts complex points and ForwardDiff
dual numbers.

# Examples

```julia-repl
julia> b = MonomialBasis(2, 2);

julia> J = PolyFunction(b, [0, 0, 0, 0.5, 0, 0.5])    # (x² + p²)/2
PolyFunction{Float64}(2 variables, order 2, 2 nonzero terms)

julia> J([0.3, 0.4])
0.125

julia> (J + J)([0.3, 0.4])                            # arithmetic gives new PolyFunctions
0.25

julia> w = eigenfunction(koopman_analysis(TaylorMap(henon_map(0.215), 2, 5)), 1)
PolyFunction{ComplexF64}(2 variables, order 5, 20 nonzero terms)
```
"""
struct PolyFunction{T<:Number}
    basis::MonomialBasis               # the monomials zᵅ⁽ⁱ⁾
    c::Vector{T}                       # coefficient cᵢ of each monomial, length basis.N
    function PolyFunction{T}(b::MonomialBasis, c::Vector{T}) where T
        length(c) == b.N || throw(DimensionMismatch("need $(b.N) coefficients"))
        new{T}(b, c)
    end
end
PolyFunction(b::MonomialBasis, c::AbstractVector{T}) where T = PolyFunction{T}(b, Vector{T}(c))

function (f::PolyFunction{T})(z::AbstractVector{S}) where {T,S}
    b = f.basis
    length(z) == b.nv || throw(DimensionMismatch("point has $(length(z)) coordinates, expected $(b.nv)"))
    mono = monomials(b, z)
    acc = zero(promote_type(T, S))
    @inbounds for i in 1:b.N
        acc += f.c[i] * mono[i]
    end
    return acc
end

nvars(f::PolyFunction) = f.basis.nv
order(f::PolyFunction) = f.basis.order
Base.:+(f::PolyFunction, g::PolyFunction) = (_same_basis(f, g); PolyFunction(f.basis, f.c + g.c))
Base.:-(f::PolyFunction, g::PolyFunction) = (_same_basis(f, g); PolyFunction(f.basis, f.c - g.c))
Base.:-(f::PolyFunction) = PolyFunction(f.basis, -f.c)
Base.:*(a::Number, f::PolyFunction) = PolyFunction(f.basis, a * f.c)
Base.:*(f::PolyFunction, a::Number) = a * f
Base.:/(f::PolyFunction, a::Number) = PolyFunction(f.basis, f.c / a)
Base.conj(f::PolyFunction) = PolyFunction(f.basis, conj(f.c))

"""
    f * g

Product of two polynomial observables, truncated at the basis order.
"""
function Base.:*(f::PolyFunction{T}, g::PolyFunction{S}) where {T,S}
    _same_basis(f, g)
    R = promote_type(T, S)
    p = _to_ctps(f.c, f.basis, R) * _to_ctps(g.c, f.basis, R)
    return PolyFunction(f.basis, _from_ctps(p, f.basis, R))
end

_same_basis(f, g) = f.basis === g.basis ||
    throw(ArgumentError("operands use different monomial bases"))

function Base.show(io::IO, f::PolyFunction{T}) where T
    print(io, "PolyFunction{", T, "}(", f.basis.nv, " variables, order ", f.basis.order,
          ", ", count(!iszero, f.c), " nonzero terms)")
end

"""
    TaylorMap(f, nv, order; T=Float64, center=nothing)
    TaylorMap(basis, coefficients)

A truncated Taylor map `z ↦ M(z)` of `nv` variables.

The first form expands the Julia function `f` (taking and returning a vector of
`nv` coordinates) to total degree `order` with PolySeries. With `center` given,
the expansion is about that point and the map is stored in deviations from it:
`δ ↦ f(center + δ) - center`, so a fixed point at `center` becomes a fixed point
at the origin, as the Koopman analysis requires.

The second form wraps an `nv × N` coefficient matrix; row `k` holds the
polynomial for output coordinate `k`.

Call the map like a function to evaluate the truncated polynomial: `m(z)`.

# Examples

```julia-repl
julia> f = henon_map(0.215);

julia> m = TaylorMap(f, 2, 5)             # expand f to order 5 about the origin
TaylorMap{Float64}(2 variables, order 5)

julia> m([0.1, 0.0]) ≈ f([0.1, 0.0])      # evaluate the truncated polynomial
true

julia> linear_part(m)                     # the one-turn matrix
2×2 Matrix{Float64}:
  0.218143  0.975917
 -0.975917  0.218143

julia> m2 = compose(m, m);                # two turns

julia> m2([0.1, 0.0]) ≈ f(f([0.1, 0.0]))
true
```
"""
struct TaylorMap{T<:Number}
    basis::MonomialBasis               # the monomials in nv variables up to the order
    c::Matrix{T}                       # nv × N coefficients: row k is the polynomial of output coordinate k
    function TaylorMap{T}(b::MonomialBasis, c::Matrix{T}) where T
        size(c) == (b.nv, b.N) ||
            throw(DimensionMismatch("coefficient matrix must be $(b.nv) × $(b.N)"))
        new{T}(b, c)
    end
end
TaylorMap(b::MonomialBasis, c::AbstractMatrix{T}) where T = TaylorMap{T}(b, Matrix{T}(c))

function TaylorMap(f, nv::Integer, ord::Integer; T::Type=Float64, center=nothing)
    b = MonomialBasis(nv, ord)
    x0 = center === nothing ? zeros(T, nv) : collect(T, center)
    length(x0) == nv || throw(DimensionMismatch("center must have $nv coordinates"))
    vars = [PolySeries.CTPS(x0[i], i, b.desc) for i in 1:nv]
    out = f(vars)
    length(out) == nv ||
        throw(DimensionMismatch("the map returned $(length(out)) coordinates, expected $nv"))
    c = zeros(T, nv, b.N)
    for k in 1:nv
        o = out[k]
        if o isa PolySeries.CTPS
            _add_scaled!(view(c, k, :), one(T), o, b)
        else
            c[k, 1] = o
        end
        center === nothing || (c[k, 1] -= x0[k])
    end
    return TaylorMap{T}(b, c)
end

"""
    TaylorMap(polys::AbstractVector{<:PolySeries.CTPS})

Wrap a vector of `nv` PolySeries polynomials in `nv` variables.
"""
function TaylorMap(polys::AbstractVector{PolySeries.CTPS{T}}) where T
    desc = first(polys).desc
    b = MonomialBasis(desc.nv, desc.order)
    length(polys) == b.nv || throw(DimensionMismatch(
        "need $(b.nv) polynomials for a map of $(b.nv) variables; use `restrict` to drop variables"))
    c = zeros(T, b.nv, b.N)
    for k in 1:b.nv
        polys[k].desc === b.desc || throw(ArgumentError("polynomials use different descriptors"))
        _add_scaled!(view(c, k, :), one(T), polys[k], b)
    end
    return TaylorMap{T}(b, c)
end

"""
    nvars(x) -> Int

Number of phase-space variables of a [`TaylorMap`](@ref) or [`PolyFunction`](@ref).
"""
nvars(m::TaylorMap) = m.basis.nv

"""
    order(x) -> Int

Truncation order (the maximum total degree) of a [`TaylorMap`](@ref) or
[`PolyFunction`](@ref).
"""
order(m::TaylorMap) = m.basis.order
Base.eltype(::TaylorMap{T}) where T = T

function (m::TaylorMap)(z::AbstractVector)
    return m.c * monomials(m.basis, z)
end

"""
    constant_part(m) -> Vector

The image of the expansion point. It must vanish for a map about a fixed point.
"""
constant_part(m::TaylorMap) = m.c[:, 1]

"""
    linear_part(m) -> Matrix

Jacobian of the map at the expansion point.
"""
linear_part(m::TaylorMap) = m.c[:, 2:m.basis.nv+1]

function Base.show(io::IO, m::TaylorMap{T}) where T
    print(io, "TaylorMap{", T, "}(", m.basis.nv, " variables, order ", m.basis.order, ")")
end

function _identity_coeffs(b::MonomialBasis, ::Type{T}) where T
    c = zeros(T, b.nv, b.N)
    for k in 1:b.nv
        c[k, k+1] = one(T)
    end
    return c
end

function _linear_coeffs(A::AbstractMatrix, b::MonomialBasis, ::Type{T}) where T
    size(A) == (b.nv, b.nv) || throw(DimensionMismatch("matrix must be $(b.nv) × $(b.nv)"))
    c = zeros(T, b.nv, b.N)
    c[:, 2:b.nv+1] .= A
    return c
end

# rows of C composed with the polynomial map whose coefficient rows are G:
# result[k, :] = coefficients of Σᵢ C[k,i] g^α(i)
function _compose_coeffs(C::AbstractMatrix, G::AbstractMatrix, b::MonomialBasis, ::Type{T}) where T
    g = [_to_ctps(view(G, k, :), b, T) for k in 1:b.nv]
    out = zeros(T, size(C, 1), b.N)
    _traverse(b, g, _needed(C, b)) do i, img
        for k in axes(C, 1)
            a = C[k, i]
            iszero(a) || _add_scaled!(view(out, k, :), T(a), img, b)
        end
    end
    return out
end

"""
    compose(f::TaylorMap, g::TaylorMap) -> TaylorMap
    compose(f::PolyFunction, g::TaylorMap) -> PolyFunction

The truncated composition `f ∘ g`. For an observable `f` and a map `g` this is
the action of the Koopman operator of `g` on `f`.
"""
function compose(f::TaylorMap{T}, g::TaylorMap{S}) where {T,S}
    _same_basis(f, g)
    R = promote_type(T, S)
    return TaylorMap{R}(f.basis, _compose_coeffs(f.c, g.c, f.basis, R))
end

function compose(f::PolyFunction{T}, g::TaylorMap{S}) where {T,S}
    _same_basis(f, g)
    R = promote_type(T, S)
    return PolyFunction(f.basis, vec(_compose_coeffs(reshape(f.c, 1, :), g.c, f.basis, R)))
end

Base.:∘(f::TaylorMap, g::TaylorMap) = compose(f, g)
Base.:∘(f::PolyFunction, g::TaylorMap) = compose(f, g)

"""
    change_coordinates(m, V, Vinv=inv(V)) -> TaylorMap

The map in new coordinates `u` with `z = V u`: `u ↦ V⁻¹ M(V u)`.
"""
function change_coordinates(m::TaylorMap{T}, V::AbstractMatrix{S},
                            Vinv::AbstractMatrix=inv(V)) where {T,S}
    b = m.basis
    R = promote_type(T, S, eltype(Vinv))
    inner = _compose_coeffs(m.c, _linear_coeffs(V, b, R), b, R)
    return TaylorMap{R}(b, Matrix{R}(Vinv) * inner)
end

"""
    inverse(m) -> TaylorMap

The truncated inverse of a map with zero constant part and invertible linear
part.
"""
function inverse(m::TaylorMap{T}) where T
    b = m.basis
    maximum(abs, constant_part(m)) == 0 ||
        throw(ArgumentError("inverse needs a map with zero constant part"))
    R = float(T)
    Ainv = inv(Matrix{R}(linear_part(m)))
    nonlinear = Matrix{R}(m.c)
    nonlinear[:, 2:b.nv+1] .= 0
    x = _linear_coeffs(Ainv, b, R)
    id = _identity_coeffs(b, R)
    for _ in 2:b.order
        x = Ainv * (id - _compose_coeffs(nonlinear, x, b, R))
    end
    return TaylorMap{R}(b, x)
end

"""
    restrict(m, keep; order=order(m)) -> TaylorMap

The map on the subset `keep` of the variables, with every other variable set
to zero and only the `keep` output components retained. Used to reduce, for
example, a 6-D map at fixed momentum to its 4-D transverse part. `order` may
also lower the truncation order.
"""
function restrict(m::TaylorMap{T}, keep::AbstractVector{<:Integer}; order::Integer=m.basis.order) where T
    b = m.basis
    allunique(keep) && all(k -> 1 <= k <= b.nv, keep) ||
        throw(ArgumentError("keep must list distinct variables of the map"))
    order <= b.order || throw(ArgumentError("cannot raise the order of a map"))
    nb = MonomialBasis(length(keep), order)
    c = zeros(T, nb.nv, nb.N)
    e = zeros(Int, b.nv)
    for i in 1:nb.N
        fill!(e, 0)
        for (new, old) in enumerate(keep)
            e[old] = nb.exps[i, new]
        end
        j = b.lookup[e]
        for (new, old) in enumerate(keep)
            c[new, i] = m.c[old, j]
        end
    end
    return TaylorMap{T}(nb, c)
end
