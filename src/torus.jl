# Invariant tori of a map, one torus at a time: a real Fourier series in the
# torus angles, z(θ) = Σₘ aₘ cos(m·θ) + bₘ sin(m·θ), whose coefficients and
# rotation vector solve the invariance equation Mᵠ(z(θ)) = z(θ + 2πν) at
# collocation angles, by Gauss–Newton with the tangent map of Mᵠ.

"""
    InvariantTorus(harmonics, coefficients, tunes, q, active)

A `d`-dimensional torus in phase space, `z(θ) = Σₖ aₖ cos(mₖ·θ) + bₖ sin(mₖ·θ)`
with `θ` a vector of `d` angles, together with the rotation it carries: the
`q`-th power of the map moves `z(θ)` to `z(θ + 2πν)`, `ν = tunes`. Call it like
a function, `t(θ)`; for `d = 1` the angle may be a number. Evaluation is
generic, so ForwardDiff can differentiate `t` with respect to the angles.

The wave vectors `mₖ` are the columns of `harmonics`; only one of each pair
`±m` is kept (the one whose first nonzero component is positive), and `m = 0`
gives the constant term. Column `2k - 1` of `coefficients` multiplies
`cos(mₖ·θ)` and column `2k` multiplies `sin(mₖ·θ)`. `active` marks the
coefficients that may be nonzero; the others are held at zero, which is how a
symmetry of the map is imposed.

A torus is usually built from a first guess with one of the constructors

    InvariantTorus(f, tunes, harmonics; q=1, mask=nothing, angles=nothing)
    InvariantTorus(orbit::AbstractMatrix, tunes, harmonics; q=1, mask=nothing)
    InvariantTorus(angles, points, tunes, harmonics; q=1, mask=nothing)
    InvariantTorus(t::InvariantTorus, harmonics; mask=nothing)

which fit the Fourier coefficients by least squares to a function of the
angles `f(θ)`, to the rows of a tracked orbit of `Mᵠ` (row `n + 1` at the
angles `2πnν`), to given points at given angles, or to another torus (its
coefficients are copied onto the new harmonics, which raises or lowers the
truncation). Then [`invariant_torus`](@ref) solves the invariance equation.

`harmonics` is an integer `H`, for all `m` with `|mᵢ| ≤ H`, or a collection of
wave vectors (tuples or vectors of `d` integers; integers for `d = 1`). The
optional `mask(c, m)` returns whether coordinate `c` may contain the harmonic
`m` (a tuple); for example the symmetry `z ↦ -z` of a map allows only odd
`m₁ + … + m_d`. `angles` are the angles at which `f` is sampled (vectors of `d`
angles, or numbers when `d = 1`); the default is quasi-random angles, twice as
many as the coefficients of any one coordinate.

# Examples

```julia-repl
julia> t = InvariantTorus(θ -> [0.3cos(θ[1]), -0.3sin(θ[1])], [0.2], 2)
InvariantTorus(1-D, 2 coordinates, 3 harmonics, tunes [0.2])

julia> t.harmonics
1×3 Matrix{Int64}:
 0  1  2

julia> t(π / 2)
2-element Vector{Float64}:
 -1.243687618906577e-17
 -0.2999999999999999
```
"""
struct InvariantTorus
    harmonics::Matrix{Int}            # wave vectors mₖ, one per column (d × h); one of each ±m, m = 0 at most once
    coefficients::Matrix{Float64}     # nv × 2h: column 2k-1 multiplies cos(mₖ·θ), column 2k multiplies sin(mₖ·θ)
    tunes::Vector{Float64}            # ν: the q-th power of the map moves z(θ) to z(θ + 2πν)
    q::Int                            # the torus is invariant under the q-th power of the map
    active::BitMatrix                 # nv × 2h: the coefficients that may be nonzero (the others stay zero)
    function InvariantTorus(harmonics::AbstractMatrix{<:Integer}, coefficients::AbstractMatrix{<:Real},
                            tunes::AbstractVector{<:Real}, q::Integer, active::AbstractMatrix{Bool})
        d, h = size(harmonics)
        d >= 1 || throw(ArgumentError("a torus needs at least one angle"))
        length(tunes) == d || throw(DimensionMismatch("$d angles need $d tunes, got $(length(tunes))"))
        size(coefficients, 2) == 2h || throw(DimensionMismatch(
            "$h harmonics need $(2h) coefficient columns, got $(size(coefficients, 2))"))
        size(active) == size(coefficients) || throw(DimensionMismatch("`active` must have the size of `coefficients`"))
        q >= 1 || throw(ArgumentError("q must be positive"))
        H = Matrix{Int}(harmonics)
        seen = Set{Vector{Int}}()
        for k in 1:h
            m = H[:, k]
            _is_canonical(m) || throw(ArgumentError(
                "harmonic $(Tuple(m)): keep only the one of ±m whose first nonzero component is positive"))
            m in seen && throw(ArgumentError("harmonic $(Tuple(m)) appears twice"))
            push!(seen, m)
        end
        A = BitMatrix(active)
        for k in 1:h
            all(iszero, view(H, :, k)) && (A[:, 2k] .= false)     # sin(0·θ) = 0
        end
        C = Matrix{Float64}(coefficients)
        C[.!A] .= 0
        return new(H, C, Vector{Float64}(tunes), Int(q), A)
    end
end

function Base.show(io::IO, t::InvariantTorus)
    d, h = size(t.harmonics)
    print(io, "InvariantTorus(", d, "-D, ", size(t.coefficients, 1), " coordinates, ", h, " harmonics, tunes ",
          round.(t.tunes; sigdigits=6), t.q == 1 ? "" : ", q = $(t.q)", ")")
end

_is_canonical(m) = (i = findfirst(!iszero, m); i === nothing || m[i] > 0)

# the wave vectors as columns of a d × h matrix, canonical (first nonzero > 0) and without repeats
function _harmonic_matrix(harmonics, d::Integer)
    if harmonics isa Integer
        harmonics >= 0 || throw(ArgumentError("the harmonic order must be non-negative"))
        r = -harmonics:harmonics
        ms = [collect(m) for m in Iterators.product(ntuple(_ -> r, d)...) if _is_canonical(m)]
        sort!(ms; by=m -> (maximum(abs, m; init=0), m))
    else
        ms = Vector{Int}[]
        for m in harmonics
            v = m isa Integer ? [Int(m)] : collect(Int, m)
            length(v) == d || throw(DimensionMismatch("harmonic $(Tuple(v)) needs $d components"))
            _is_canonical(v) || (v = -v)
            v in ms || push!(ms, v)
        end
    end
    isempty(ms) && throw(ArgumentError("no harmonics"))
    return reduce(hcat, ms)
end

function _active_matrix(H::Matrix{Int}, nv::Integer, mask)
    A = trues(nv, 2size(H, 2))
    for k in axes(H, 2)
        if mask !== nothing
            m = Tuple(H[:, k])
            for c in 1:nv
                A[c, 2k-1] = A[c, 2k] = mask(c, m)
            end
        end
        all(iszero, view(H, :, k)) && (A[:, 2k] .= false)     # sin(0·θ) = 0
    end
    return A
end

# basis values cos(mₖ·θ), sin(mₖ·θ) at θ (a number when d = 1); generic in the angle type
function _torus_basis(H::Matrix{Int}, θ)
    d, h = size(H)
    T = float(eltype(θ))
    e = Vector{T}(undef, 2h)
    @inbounds for k in 1:h
        a = zero(T)
        for i in 1:d
            a += H[i, k] * θ[i]
        end
        s, c = sincos(a)
        e[2k-1] = c
        e[2k] = s
    end
    return e
end

# derivative of the basis values with respect to θᵢ
function _torus_slope(H::Matrix{Int}, θ, i::Integer)
    h = size(H, 2)
    T = float(eltype(θ))
    e = Vector{T}(undef, 2h)
    @inbounds for k in 1:h
        a = zero(T)
        for j in axes(H, 1)
            a += H[j, k] * θ[j]
        end
        s, c = sincos(a)
        e[2k-1] = -H[i, k] * s
        e[2k] = H[i, k] * c
    end
    return e
end

function (t::InvariantTorus)(θ)
    length(θ) == size(t.harmonics, 1) || throw(DimensionMismatch(
        "the torus has $(size(t.harmonics, 1)) angles, got $(length(θ))"))
    return t.coefficients * _torus_basis(t.harmonics, θ)
end

# the angles as the columns of a d × n matrix
function _angle_matrix(angles, d::Integer)
    n = length(angles)
    Θ = Matrix{Float64}(undef, d, n)
    for (g, θ) in enumerate(angles)
        length(θ) == d || throw(DimensionMismatch("an angle point needs $d components"))
        for i in 1:d
            Θ[i, g] = θ[i]
        end
    end
    return Θ
end

# Additive recurrence θₖ = 2π (offset + k α) mod 2π with αᵢ = φ⁻ⁱ, φ the real root of
# φᵈ⁺¹ = φ + 1 (the golden ratio for d = 1): well-spread quasi-random angles.
function _quasi_random_angles(d::Integer, n::Integer; offset::Real=0.0)
    φ = 2.0
    for _ in 1:100
        φ = (1 + φ)^(1 / (d + 1))
    end
    α = [φ^(-i) for i in 1:d]
    Θ = Matrix{Float64}(undef, d, n)
    for k in 1:n, i in 1:d
        Θ[i, k] = 2π * mod(offset + k * α[i], 1)
    end
    return Θ
end

# Default angles: quasi-random, twice as many equations as unknowns. For a fit, each coordinate
# gets twice as many points as it has coefficients; for the torus equations, nv equations per
# angle against all the coefficients. Oversampling keeps Gauss–Newton away from the spurious
# solutions that collocation with as many equations as unknowns admits.
_fit_angles(active::BitMatrix, d) = _quasi_random_angles(d, 2maximum(count(active; dims=2)))
_collocation_angles(active::BitMatrix, d) = _quasi_random_angles(d, cld(2count(active), size(active, 1)))

function _fit_torus(Θ::Matrix{Float64}, Z::Matrix{Float64}, ν, H::Matrix{Int}, q, active::BitMatrix)
    nv = size(Z, 1)
    E = reduce(vcat, [transpose(_torus_basis(H, view(Θ, :, g))) for g in axes(Θ, 2)])
    C = zeros(nv, 2size(H, 2))
    for c in 1:nv
        cols = findall(view(active, c, :))
        isempty(cols) && continue
        size(Θ, 2) >= length(cols) || throw(ArgumentError(
            "$(size(Θ, 2)) points cannot determine $(length(cols)) coefficients"))
        C[c, cols] = E[:, cols] \ Z[c, :]
    end
    return InvariantTorus(H, C, ν, q, active)
end

function InvariantTorus(angles::AbstractVector, points::AbstractVector, tunes::AbstractVector, harmonics;
                        q::Integer=1, mask=nothing)
    d = length(tunes)
    length(angles) == length(points) || throw(DimensionMismatch("need one angle point per phase-space point"))
    H = _harmonic_matrix(harmonics, d)
    Z = reduce(hcat, [collect(Float64, z) for z in points])
    return _fit_torus(_angle_matrix(angles, d), Z, tunes, H, q, _active_matrix(H, size(Z, 1), mask))
end

function InvariantTorus(orbit::AbstractMatrix, tunes::AbstractVector, harmonics; q::Integer=1, mask=nothing)
    d = length(tunes)
    H = _harmonic_matrix(harmonics, d)
    Θ = reduce(hcat, [2π .* n .* collect(Float64, tunes) for n in 0:size(orbit, 1)-1])
    Z = Matrix{Float64}(transpose(orbit))
    return _fit_torus(Θ, Z, tunes, H, q, _active_matrix(H, size(Z, 1), mask))
end

function InvariantTorus(f, tunes::AbstractVector, harmonics; q::Integer=1, mask=nothing, angles=nothing)
    d = length(tunes)
    H = _harmonic_matrix(harmonics, d)
    z0 = f(d == 1 ? 0.0 : zeros(d))
    active = _active_matrix(H, length(z0), mask)
    Θ = angles === nothing ? _fit_angles(active, d) : _angle_matrix(angles, d)
    Z = reduce(hcat, [collect(Float64, f(d == 1 ? Θ[1, g] : Θ[:, g])) for g in axes(Θ, 2)])
    return _fit_torus(Θ, Z, tunes, H, q, active)
end

function InvariantTorus(t::InvariantTorus, harmonics; mask=nothing)
    d = size(t.harmonics, 1)
    nv = size(t.coefficients, 1)
    H = _harmonic_matrix(harmonics, d)
    old = Dict(t.harmonics[:, k] => k for k in axes(t.harmonics, 2))
    C = zeros(nv, 2size(H, 2))
    for k in axes(H, 2)
        j = get(old, H[:, k], 0)
        j == 0 || (C[:, 2k-1:2k] .= t.coefficients[:, 2j-1:2j])
    end
    return InvariantTorus(H, C, t.tunes, t.q, _active_matrix(H, nv, mask))
end

_map_power(M, q::Integer) = q == 1 ? M : z -> (for _ in 1:q; z = M(z); end; z)

# the anchor conditions z_c(0) = value, as (coordinate, value) pairs
function _anchor_conditions(anchor, t::InvariantTorus)
    nv = size(t.coefficients, 1)
    d = size(t.harmonics, 1)
    if anchor === nothing
        nv == 2d || throw(ArgumentError(
            "a $d-D torus in $nv dimensions has fewer angles than degrees of freedom: give `anchor` " *
            "(for example pairs coordinate => value at θ = 0)"))
        anchor = t(zeros(d))
    end
    if eltype(anchor) <: Pair
        conds = [(Int(c), Float64(v)) for (c, v) in anchor]
        all(c -> 1 <= c[1] <= nv, conds) || throw(ArgumentError("anchor coordinates must be in 1:$nv"))
        return conds
    end
    length(anchor) == nv || throw(DimensionMismatch("the anchor point needs $nv coordinates"))
    return [(c, Float64(anchor[c])) for c in 1:nv]
end

# Residual and (optionally) Jacobian of the torus equations. Unknowns: the active coefficients
# (column-major linear indices `act`), then the tunes unless they are fixed.
function _torus_system(G, C::Matrix{Float64}, ν::Vector{Float64}, H::Matrix{Int}, Θ::Matrix{Float64},
                       E::Matrix{Float64}, conds, act::Vector{Int}, fix_tunes::Bool, jacobian::Bool)
    nv = size(C, 1)
    d, ng = size(Θ)
    nu = length(act)
    ncol = nu + (fix_tunes ? 0 : d)
    m = nv * ng + length(conds)
    r = zeros(m)
    A = jacobian ? zeros(m, ncol) : nothing
    shift = 2π .* ν
    for g in 1:ng
        e = view(E, :, g)
        θs = view(Θ, :, g) .+ shift
        es = _torus_basis(H, θs)
        x = C * e
        rows = nv * (g - 1) .+ (1:nv)
        y = G(x)
        r[rows] .= y .- C * es
        jacobian || continue
        J = ForwardDiff.jacobian(G, x)
        @inbounds for (a, li) in enumerate(act)
            c, col = mod1(li, nv), cld(li, nv)
            ek = e[col]
            for i in 1:nv
                A[rows[i], a] = ek * J[i, c]
            end
            A[rows[c], a] -= es[col]
        end
        if !fix_tunes
            for i in 1:d
                A[rows, nu+i] .= -2π .* (C * _torus_slope(H, θs, i))
            end
        end
    end
    e0 = _torus_basis(H, zeros(d))
    for (k, (c, v)) in enumerate(conds)
        row = nv * ng + k
        r[row] = dot(view(C, c, :), e0) - v
        jacobian || continue
        for (a, li) in enumerate(act)
            mod1(li, nv) == c && (A[row, a] = e0[cld(li, nv)])
        end
    end
    return r, A
end

"""
    invariant_torus(M, guess::InvariantTorus; anchor=nothing, fix_tunes=false,
                    angles=nothing, iterations=30, tol=1e-13)
        -> (torus, residual, converged)

Solve the invariance equation of a torus of the map `M`,

    Mᵠ(z(θ)) = z(θ + 2πν),

for the Fourier coefficients of `z` (on the harmonics of `guess`) and the
rotation vector `ν`, by Gauss–Newton from `guess`. The equations are imposed at
collocation angles; each step needs `Mᵠ` and its tangent map (ForwardDiff) at
those angles and no tracking. `q = guess.q`, and a symmetry imposed by
`guess.active` is kept.

The invariance equation leaves a `2d`-parameter family of solutions: the `d`
phases of `θ` and, for a family of tori, `d` more parameters (the tunes). They
are fixed by conditions at `θ = 0`:

- `anchor = z0`, a phase-space point: `z(0) = z0`, the torus through `z0`.
  This is the default, with `z0 = guess(0)`, when the torus has as many angles
  as degrees of freedom.
- `anchor = [c₁ => v₁, …]`: `z_c(0) = v` for the listed coordinates. A
  lower-dimensional torus (fewer angles than degrees of freedom, such as the
  tori of `Mᵠ` that a resonance leaves) needs this form: for example `p_y(0) = 0`
  to fix the phase and `y(0) = y0` to pick the member of the family.
- `fix_tunes = true` keeps `ν = guess.tunes` and replaces `d` of the anchor
  conditions.

The default collocation `angles` are quasi-random (an additive recurrence),
with twice as many equations as unknowns, and the equations are solved by least
squares. With exactly as many equations as unknowns, for example on the grid of
`2Kᵢ + 1` angles along each `θᵢ` for the harmonics `|mᵢ| ≤ Kᵢ`, the equations
also admit spurious solutions that satisfy them on the grid but not between its
points, and from a poor first guess Gauss–Newton can end on one. Pass `angles`
(a vector of angle vectors, or of numbers when `d = 1`) to choose them.

Each step is a least-squares solve with backtracking. The iteration stops when
the largest collocation residual is below `tol` or a step no longer reduces the
residual by 0.1 %. `converged` reports that it stopped this way, at a
stationary point of the least-squares problem, before `iterations` ran out;
`residual` is the largest residual of the equations at the collocation angles.
A stationary point is not necessarily a torus: from a poor first guess the
iteration can stall with a large residual, so check `residual`, measure the
error between the collocation angles with [`torus_error`](@ref), and compare
with tracking with [`torus_deviation`](@ref).

# Examples

The torus through `(0.1, 0, 0.1, 0)` of the 4-D Hénon map, from a first guess
built with the Koopman eigenfunctions:

```julia-repl
julia> f = henon_map_4d(0.282, 0.6135); W = eigenfunction_map(koopman_analysis(TaylorMap(f, 4, 5)));

julia> z0 = [0.1, 0.0, 0.1, 0.0]; w0 = W(z0);

julia> guess = InvariantTorus(θ -> from_eigenfunctions(W, w0 .* cis.(θ); guess=z0).point, W.tunes, 8);

julia> s = invariant_torus(f, guess; anchor=z0);

julia> s.torus.tunes, s.converged
([0.2838251434925689, -0.3865863308488543], true)

julia> torus_error(f, s.torus)                     # the truncation at |mᵢ| ≤ 8
2.1688871774276703e-8

julia> o = orbit(f, z0, 16384); s.torus.tunes - [tune_naff(o, 1), tune_naff(o, 2)]
2-element Vector{Float64}:
 -6.195726709457006e-10
  6.241932526407368e-10
```
"""
function invariant_torus(M, guess::InvariantTorus; anchor=nothing, fix_tunes::Bool=false,
                         angles=nothing, iterations::Integer=30, tol::Real=1e-13)
    H = guess.harmonics
    d = size(H, 1)
    nv = size(guess.coefficients, 1)
    conds = _anchor_conditions(anchor, guess)
    length(conds) + (fix_tunes ? d : 0) >= 2d || throw(ArgumentError(
        "a $d-D torus needs $(2d) conditions (anchor coordinates, plus $d if the tunes are fixed), " *
        "got $(length(conds) + (fix_tunes ? d : 0))"))
    Θ = angles === nothing ? _collocation_angles(guess.active, d) : _angle_matrix(angles, d)
    act = findall(vec(guess.active))
    nu = length(act)
    neq = nv * size(Θ, 2) + length(conds)
    neq >= nu + (fix_tunes ? 0 : d) || throw(ArgumentError(
        "$(size(Θ, 2)) collocation angles give $neq equations for $(nu + (fix_tunes ? 0 : d)) unknowns: " *
        "use more angles"))
    G = _map_power(M, guess.q)
    E = reduce(hcat, [_torus_basis(H, view(Θ, :, g)) for g in axes(Θ, 2)])
    C, ν = copy(guess.coefficients), copy(guess.tunes)
    system(C, ν, jacobian) = _torus_system(G, C, ν, H, Θ, E, conds, act, fix_tunes, jacobian)
    r, _ = system(C, ν, false)
    res = norm(r)
    converged = false
    for _ in 1:iterations
        all(isfinite, r) || break
        if maximum(abs, r) <= tol
            converged = true
            break
        end
        _, A = system(C, ν, true)
        δ = qr!(A) \ r
        all(isfinite, δ) || break
        accepted, stalled = false, false
        s = 1.0
        for _ in 0:12
            Cn = copy(C)
            Cn[act] .-= s .* view(δ, 1:nu)
            νn = fix_tunes ? ν : ν .- s .* view(δ, nu+1:nu+d)
            rn, _ = system(Cn, νn, false)
            resn = norm(rn)
            if all(isfinite, rn) && resn < res
                stalled = resn > 0.999res
                C, ν, r, res = Cn, νn, rn, resn
                accepted = true
                break
            end
            s /= 2
        end
        if !accepted || stalled
            converged = true
            break
        end
    end
    converged &= all(isfinite, r)
    torus = InvariantTorus(H, C, ν, guess.q, guess.active)
    return (torus=torus, residual=maximum(abs, r), converged=converged)
end

"""
    torus_error(M, t::InvariantTorus; n=500, angles=nothing) -> Float64

Invariance error of the torus `t` of the map `M`: the largest
`|Mᵠ(z(θ)) - z(θ + 2πν)|` over `n` quasi-random angles, which avoid the
collocation angles of [`invariant_torus`](@ref) (or over the given `angles`).
At the collocation angles the equations hold by construction, so this is the
error of the truncated Fourier series.

# Examples

```julia-repl
julia> f = henon_map(0.205); t = InvariantTorus(θ -> [0.01cos(θ), -0.01sin(θ)], [0.205], 1);

julia> torus_error(f, t)                     # the linear circle: off by the nonlinearity
9.99994695190785e-5

julia> torus_error(f, invariant_torus(f, InvariantTorus(t, 6)).torus)
8.437529245694959e-15
```
"""
function torus_error(M, t::InvariantTorus; n::Integer=500, angles=nothing)
    d = size(t.harmonics, 1)
    Θ = angles === nothing ? _quasi_random_angles(d, n; offset=0.5) : _angle_matrix(angles, d)
    G = _map_power(M, t.q)
    shift = 2π .* t.tunes
    return maximum(axes(Θ, 2)) do g
        θ = Θ[:, g]
        norm(G(t(θ)) - t(θ .+ shift))
    end
end

"""
    torus_deviation(M, t::InvariantTorus, steps; θ0=zeros(d)) -> Vector{Float64}

Compare tracking with the torus `t`: the distance `|Mᵠⁿ(z(θ0)) - z(θ0 + 2πnν)|`
between the orbit of `Mᵠ` from the torus point `z(θ0)` and the point the torus
predicts after `n` steps, for every `n` in `steps` (numbers of applications of
`Mᵠ`, that is `qn` turns). The orbit is tracked once, to the largest `n`. Once
it is lost (not finite) the distances are `Inf`.

On a regular torus the distance grows slowly, from the error of the tunes and
of the series; near a hyperbolic torus it grows exponentially.

# Examples

```julia-repl
julia> f = henon_map(0.205); t = invariant_torus(f, InvariantTorus(θ -> [0.1cos(θ), -0.1sin(θ)], [0.205], 12)).torus;

julia> torus_deviation(f, t, [1, 10, 100, 1000])
4-element Vector{Float64}:
 1.5513936487322333e-13
 2.301035006523835e-13
 1.9511202600283885e-13
 4.247160724631333e-13
```
"""
function torus_deviation(M, t::InvariantTorus, steps; θ0=nothing)
    d = size(t.harmonics, 1)
    θ = θ0 === nothing ? zeros(d) : collect(Float64, θ0)
    length(θ) == d || throw(DimensionMismatch("θ0 needs $d angles"))
    ns = collect(Int, steps)
    all(>=(0), ns) || throw(ArgumentError("steps must be non-negative"))
    out = fill(Inf, length(ns))
    isempty(ns) && return out
    order = sortperm(ns)
    G = _map_power(M, t.q)
    z = t(θ)
    n = 0
    shift = 2π .* t.tunes
    for i in order
        while n < ns[i]
            z = G(z)
            n += 1
            all(isfinite, z) || return out
        end
        out[i] = norm(z - t(θ .+ n .* shift))
    end
    return out
end

# the symplectic form of canonical pairs (x₁, p₁, x₂, p₂, …)
function _symplectic_form(nv::Integer)
    J = zeros(nv, nv)
    for k in 1:2:nv
        J[k, k+1], J[k+1, k] = 1, -1
    end
    return J
end

"""
    transverse_growth(M, t::InvariantTorus, steps; ε=1e-6, angles=nothing) -> (growth, rates)

Transverse stability of a lower-dimensional torus `t` of the map `M`: a torus
with `n` angles in a map of `N` degrees of freedom, `n < N` (such as a torus of
`Mᵠ` at a resonance), has `N - n` transverse degrees of freedom, and the
function returns the growth of each.

The tangents `∂z/∂θᵢ` of the torus and the directions `∂z/∂νᵢ` along its family
span an invariant symplectic subspace of dimension `2n` at each point; its
symplectic complement, of dimension `2(N - n)`, is invariant too. The tangent
map of `Mᵠ` is followed on the complement along the torus, on a frame that is
re-orthonormalised at every step (QR, the usual method for Lyapunov exponents,
so that a slower rate is not lost under a faster one). The logarithms of the
stretches of the frame vectors, summed over the steps, come in `N - n` pairs
`±σₖ n`, as the map is symplectic; the larger of each pair is kept.

For every `n` in `steps` (positive numbers of applications of `Mᵠ`, that is
`qn` turns), row `i` of the two `length(steps) × (N - n)` matrices holds:

- `growth`: the growth factors `exp(σₖ qn)`, largest first, one per transverse
  degree of freedom. An elliptic pair stays bounded; a hyperbolic one grows
  exponentially. (The factors overflow to `Inf` past `exp(709)`; the rates do not.)
- `rates`: the finite-time transverse Lyapunov exponents per turn, `log(growth) / qn`.
  They tend to `σₖ` like `1/n`. The difference between two steps,
  `log(growth[j, k] / growth[i, k]) / q(nⱼ - nᵢ)`, converges much faster.

The family directions come from the tori at the tunes `ν ± ε eᵢ`, solved with
[`invariant_torus`](@ref) from `t` with fixed tunes on the collocation `angles`
(pass those `t` was solved on), so `t` should be solved accurately first.

# Examples

The 1-D torus `y = p_y = z = p_z = 0` of a 6-D map that is McMillan in
`(x, pₓ)` and hyperbolic in the two other planes, with the exponents
`log(2 + √3)` and `log((3 + √5)/2)` per turn:

```julia-repl
julia> M = z -> [mcmillan_map(1.6, 1.0)(z[1:2]); 2z[3] + z[4]; z[3] + z[4]; 3z[5] + z[6]; 2z[5] + z[6]];

julia> g = InvariantTorus(θ -> [0.2cos(θ), -0.2sin(θ), 0, 0, 0, 0], [0.11], 16);

julia> t = invariant_torus(M, g; anchor=[1 => 0.2, 2 => 0.0]).torus
InvariantTorus(1-D, 6 coordinates, 17 harmonics, tunes [0.115686])

julia> G = transverse_growth(M, t, [40, 80]).growth;

julia> log.(G[2, :] ./ G[1, :]) ./ 40, [log(2 + sqrt(3)), log((3 + sqrt(5)) / 2)]
([1.316957896924819, 0.9624236501192058], [1.3169578969248166, 0.9624236501192069])
```
"""
function transverse_growth(M, t::InvariantTorus, steps; ε::Real=1e-6, angles=nothing)
    H = t.harmonics
    d = size(H, 1)
    nv = size(t.coefficients, 1)
    2d < nv || throw(ArgumentError(
        "a $d-D torus in $nv dimensions has no transverse directions: it needs fewer than $(nv ÷ 2) angles"))
    ns = collect(Int, steps)
    all(>=(1), ns) || throw(ArgumentError("steps must be positive"))
    # neighbouring tori at fixed tunes ν ± ε eᵢ, with the phase fixed by d well-conditioned coordinates
    θ0 = zeros(d)
    T0 = reduce(hcat, [t.coefficients * _torus_slope(H, θ0, i) for i in 1:d])
    coords = qr(transpose(T0), ColumnNorm()).p[1:d]
    z0 = t(θ0)
    anchor = [c => z0[c] for c in coords]
    family = map(1:d) do i
        nb = map((1, -1)) do sgn
            ν = copy(t.tunes)
            ν[i] += sgn * ε
            g = InvariantTorus(H, t.coefficients, ν, t.q, t.active)
            s = invariant_torus(M, g; anchor=anchor, fix_tunes=true, angles=angles)
            s.converged || throw(ErrorException("the neighbouring torus at ν ± ε did not converge"))
            s.torus.coefficients
        end
        (nb[1] - nb[2]) ./ 2ε
    end
    Jω = _symplectic_form(nv)
    function frame(θ)
        V = [reduce(hcat, [t.coefficients * _torus_slope(H, θ, i) for i in 1:d]) reduce(hcat, [N * _torus_basis(H, θ) for N in family])]
        return nullspace(transpose(V) * Jω)
    end
    G = _map_power(M, t.q)
    shift = 2π .* t.tunes
    nt = nv - 2d                                   # dimension of the transverse subspace
    logs = fill(NaN, length(ns), nt ÷ 2)
    Λ = zeros(nt)                                  # summed log stretches of the frame vectors
    Q = Matrix{Float64}(I, nt, nt)                 # the frame, in the basis E of the complement
    θ = copy(θ0)
    E = frame(θ)
    for k in 1:maximum(ns)
        θn = θ0 .+ k .* shift
        En = frame(θn)
        F = qr(transpose(En) * (ForwardDiff.jacobian(G, t(θ)) * (E * Q)))
        Q = Matrix(F.Q)
        Λ .+= log.(abs.(diag(F.R)))
        θ, E = θn, En
        for (i, n) in enumerate(ns)
            n == k && (logs[i, :] .= view(sort(Λ; rev=true), 1:nt÷2))
        end
    end
    return (growth=exp.(logs), rates=logs ./ (t.q .* ns))
end
