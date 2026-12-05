# Nonlinear normal form of a Taylor map in complex linear normal coordinates.

"""
    NormalForm

Result of [`normal_form`](@ref). With `u` the complex linear normal
coordinates and `ζ` the nonlinear ones,

    u = A(ζ),   ζ = Ainv(u),   G ∘ A = A ∘ N,

where `G` is the one-turn map in `u` and the normal-form map `N` keeps only
resonant terms. Without resonances `N` is an amplitude-dependent rotation,
`ζⱼ ↦ exp(2πi νⱼ(|ζ|²)) ζⱼ`. `min_denominator` is the smallest `|λⱼ - λᵅ|`
divided by.

# Examples

```julia-repl
julia> nf = normal_form(TaylorMap(henon_map(0.215), 2, 9))
NormalForm(2 variables, order 9, linear tunes [0.215], min denominator 0.406)

julia> x = [0.2, 0.0];

julia> tunes(nf, x)
1-element Vector{Float64}:
 0.21363134504127423

julia> normal_coordinates(nf, x)          # ζ₁
1-element Vector{ComplexF64}:
 0.20322211302326007 + 0.02023018297336264im

julia> actions(nf, x)                     # |ζ₁|²/2
1-element Vector{Float64}:
 0.02085424376238721

julia> detuning(nf)                       # ∂ν₁/∂J₁
1×1 Matrix{Float64}:
 -0.06475054062780894
```
"""
struct NormalForm
    normalization::LinearNormalization # linear normal coordinates u of the map's linear part
    A::TaylorMap{ComplexF64}           # u = A(ζ): nonlinear normal coordinates → linear ones
    Ainv::TaylorMap{ComplexF64}        # ζ = Ainv(u): the inverse transformation
    N::TaylorMap{ComplexF64}           # normal-form map in ζ, with G ∘ A = A ∘ N
    min_denominator::Float64           # smallest |λⱼ - λᵅ| divided by; small → nearby resonance
    resonances::Vector{Vector{Int}}    # resonance vectors r whose terms stay in N
end

function Base.show(io::IO, nf::NormalForm)
    print(io, "NormalForm(", nvars(nf.A), " variables, order ", order(nf.A),
          ", linear tunes ", round.(nf.normalization.tunes, digits=6),
          ", min denominator ", round(nf.min_denominator, sigdigits=3), ")")
end

linear_tunes(nf::NormalForm) = nf.normalization.tunes

"""
    normal_form(m::TaylorMap; order=order(m), resonances=[], tol=1e-9,
                normalization=linear_normalization(m))

Order-by-order normal form of the real map `m` about its fixed point at the
origin. At each degree the homological equation
`(λ_c - λᵅ) a = n + R` is solved for the transformation coefficient `a`; terms
with `|λ_c - λᵅ| ≤ tol`, or lying on one of the `resonances` (integer vectors
`r` with `r · ν` near an integer), are kept in the normal-form map instead.

See [`tunes`](@ref), [`actions`](@ref), [`normal_coordinates`](@ref) and
[`detuning`](@ref).
"""
function normal_form(m::TaylorMap{<:Real}; order::Integer=m.basis.order,
                     resonances=Vector{Int}[], tol::Real=1e-9,
                     normalization::LinearNormalization=linear_normalization(m))
    iseven(nvars(m)) || throw(ArgumentError("the map must have an even number of variables"))
    order == m.basis.order || (m = restrict(m, 1:nvars(m); order=order))
    b = m.basis
    n = b.nv
    nd = n ÷ 2
    res = [collect(Int, r) for r in resonances]
    G = _normal_coordinates_map(m, normalization)
    Λ = [_component_lambda(normalization, c) for c in 1:n]
    lamα = [prod(Λ[v]^b.exps[i, v] for v in 1:n) for i in 1:b.N]
    modenum = _mode_numbers(b)
    A = _identity_coeffs(b, ComplexF64)
    Nf = _linear_coeffs(Diagonal(Λ), b, ComplexF64)
    mindenom = Inf
    for k in 2:b.order
        R = _compose_coeffs(A, Nf, b, ComplexF64) - _compose_coeffs(G.c, A, b, ComplexF64)
        for i in b.blocks[k+1], c in 1:n
            r = R[c, i]
            iszero(r) && continue
            den = Λ[c] - lamα[i]
            ec = zeros(Int, nd)
            ec[(c+1)÷2] = isodd(c) ? 1 : -1
            if abs(den) <= tol || _on_resonance(view(modenum, i, :) .- ec, res)
                Nf[c, i] = -r
            else
                A[c, i] = r / den
                mindenom = min(mindenom, abs(den))
            end
        end
    end
    Amap = TaylorMap{ComplexF64}(b, A)
    return NormalForm(normalization, Amap, inverse(Amap), TaylorMap{ComplexF64}(b, Nf), mindenom, res)
end

"""
    normal_coordinates(nf, x) -> Vector{ComplexF64}

The nonlinear normal coordinates `ζⱼ` (one per degree of freedom) of the
phase-space point `x`. `|ζⱼ|²/2` is the nonlinear action.
"""
function normal_coordinates(nf::NormalForm, x::AbstractVector)
    return nf.Ainv(nf.normalization.Vinv * x)[1:2:end]
end

"""
    actions(ka::KoopmanAnalysis, x) -> Vector{Float64}
    actions(nf::NormalForm, x) -> Vector{Float64}

The nonlinear action of every degree of freedom at the phase-space point `x`:
`|wⱼ|²/2` from the Koopman eigenfunctions (see [`action`](@ref)), or `|ζⱼ|²/2`
from the normal-form coordinates.
"""
function actions(nf::NormalForm, x::AbstractVector)
    return abs2.(normal_coordinates(nf, x)) ./ 2
end

"""
    tunes(ka::KoopmanAnalysis, x) -> Vector{Float64}
    tunes(nf::NormalForm, x) -> Vector{Float64}

The amplitude-dependent tune of every degree of freedom at the phase-space
point `x`, from the Koopman phase advance (see [`tune`](@ref)) or from the
rotation of the normal-form map `N`. A matrix whose rows are the points of one
orbit gives the average over the orbit.
"""
function tunes(nf::NormalForm, x::AbstractVector)
    ζ = nf.Ainv(nf.normalization.Vinv * x)
    Nζ = nf.N(ζ)
    nd = length(ζ) ÷ 2
    return [nf.normalization.tunes[j] +
            angle(Nζ[2j-1] / (nf.normalization.lambda[j] * ζ[2j-1])) / (2π) for j in 1:nd]
end

function tunes(nf::NormalForm, orbit::AbstractMatrix)
    return sum(tunes(nf, view(orbit, i, :)) for i in axes(orbit, 1)) ./ size(orbit, 1)
end

"""
    detuning(nf) -> Matrix{Float64}

First-order amplitude detuning coefficients `∂νⱼ/∂Jₖ` (row `j`, column `k`),
with `J` the action in the units of the phase-space coordinates.
"""
function detuning(nf::NormalForm)
    b = nf.N.basis
    b.order >= 3 || throw(ArgumentError("detuning needs a normal form of order ≥ 3"))
    nd = b.nv ÷ 2
    D = zeros(Float64, nd, nd)
    for j in 1:nd, k in 1:nd
        e = zeros(Int, b.nv)
        e[2j-1] += 1
        e[2k-1] += 1
        e[2k] += 1
        c = nf.N.c[2j-1, b.lookup[e]] / nf.normalization.lambda[j]
        D[j, k] = imag(c) / π
    end
    return D
end
