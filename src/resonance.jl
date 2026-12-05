# Resonance bookkeeping.

"""
    resonance_table(tunes; max_order=6, nmax=20)

Resonances `n · ν = integer` closest to the working point, as a vector of
named tuples `(n, order, distance)` sorted by `distance = |n · ν - round(n · ν)|`.
`n` runs over integer vectors with `Σ|nₖ| ≤ max_order`, one representative of
each `±n` pair. Accepts a tune vector, a [`LinearNormalization`](@ref), a
[`KoopmanAnalysis`](@ref) or a [`NormalForm`](@ref).
"""
function resonance_table(tunes::AbstractVector{<:Real}; max_order::Integer=6, nmax::Integer=20)
    rows = NamedTuple{(:n, :order, :distance),Tuple{Vector{Int},Int,Float64}}[]
    for n in _resonance_vectors(length(tunes), max_order)
        x = dot(n, tunes)
        push!(rows, (n=n, order=sum(abs, n), distance=abs(x - round(x))))
    end
    sort!(rows; by=r -> (r.distance, r.order))
    return rows[1:min(nmax, length(rows))]
end

# The integer vectors n with 1 ≤ Σ|nₖ| ≤ max_order in nd dimensions, one of each
# ±n pair (the one whose first nonzero entry is positive).
function _resonance_vectors(nd::Integer, max_order::Integer)
    out = Vector{Int}[]
    for t in Iterators.product(ntuple(_ -> -max_order:max_order, nd)...)
        n = collect(Int, t)
        1 <= sum(abs, n) <= max_order || continue
        n[findfirst(!=(0), n)] > 0 && push!(out, n)
    end
    return out
end

# |n · ν - k| for the resonance n · ν = k nearest to ν among the vectors ns
function _resonance_distance(ν, ns)
    d = Inf
    for n in ns
        x = sum(n[j] * ν[j] for j in eachindex(n))
        d = min(d, abs(x - round(x)))
    end
    return d
end

# "3ν₁ − 2ν₂ = 0", "5ν₁ = 1"
function _resonance_label(n::AbstractVector{<:Integer}, k::Integer)
    s = ""
    for (j, c) in enumerate(n)
        c == 0 && continue
        term = (abs(c) == 1 ? "" : string(abs(c))) * "ν" * _subscript(j)
        s = isempty(s) ? (c < 0 ? "−" : "") * term : s * (c < 0 ? " − " : " + ") * term
    end
    return s * " = " * (k < 0 ? "−" : "") * string(abs(k))
end

resonance_table(x; kwargs...) = resonance_table(linear_tunes(x); kwargs...)

"""
    driving_terms(ka, j; amplitude=1, nmax=10)

The largest non-degenerate terms of the Koopman eigenfunction of degree of
freedom `j`, in the complex linear normal coordinates `(z₁, z̄₁, z₂, z̄₂, …)`.
Each entry is a named tuple `(exponents, n, coefficient, denominator, size)`:
`coefficient` multiplies the monomial `uᵅ` in `wⱼ`, `n` is the resonance vector
it drives (the term rotates with `n · ν` relative to `zⱼ`), and
`denominator = |λᵅ - λⱼ|` is the distance from that resonance. A large term
with a small denominator identifies the resonance that distorts the invariant
tori.

A term of degree `d` scales with amplitude as `|z|^d`, so the ranking depends
on where in phase space it is asked: entries are sorted by
`size = |coefficient| * amplitude^(d-1)`, the term relative to the linear one
at `|zₖ| = √(2Jₖ) = amplitude`.
"""
function driving_terms(ka::KoopmanAnalysis, j::Integer; amplitude::Real=1, nmax::Integer=10)
    mode = ka.modes[j]
    b = ka.map.basis
    row = mode.W[mode.pivot, :]
    modenum = _mode_numbers(b)
    indeg = falses(b.N)
    indeg[mode.indices] .= true
    rows = NamedTuple{(:exponents, :n, :coefficient, :denominator, :size),
                      Tuple{Vector{Int},Vector{Int},ComplexF64,Float64,Float64}}[]
    for i in 2:b.N
        (indeg[i] || iszero(row[i])) && continue
        n = modenum[i, :]
        n[j] -= 1
        push!(rows, (exponents=b.exps[i, :], n=n, coefficient=row[i],
                     denominator=abs(ka.K[i, i] - mode.lambda),
                     size=abs(row[i]) * float(amplitude)^(b.degree[i] - 1)))
    end
    sort!(rows; by=r -> -r.size)
    return rows[1:min(nmax, length(rows))]
end
