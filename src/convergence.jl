# The convergence map: the iterative construction of an invariant torus in the
# angles of the Koopman eigenfunctions, and its convergence metric.

# Discrete Fourier transform of an array on a grid of angles: the matrix E[d]
# applied along dimension d, for every d.
function _transform_grid(A::Array{ComplexF64,N}, E) where N
    for d in 1:N
        perm = (d, ntuple(k -> k < d ? k : k + 1, N - 1)...)
        B = permutedims(A, perm)
        sz = size(B)
        B = reshape(E[d] * reshape(B, sz[1], :), sz)
        A = permutedims(B, invperm(perm))
    end
    return A
end

"""
    convergence_metric(M, W, z0; n=17, iterations=20, bound=Inf)
        -> (metric, residuals, tunes, iteration)

The iterative construction of the invariant torus of the map `M` through
`z0`, and its convergence metric `C` (Wan and Hao, Phys. Rev. Accel. Beams 29,
104701). `W` is an [`EigenfunctionMap`](@ref), or a [`KoopmanAnalysis`](@ref)
to build one from. Evaluated over a grid of starting points, `C` is the
convergence map: an indicator of regular motion that needs no long-term
tracking.

The torus is parametrised by the angles of the eigenfunctions. On a grid of
`n` angles per degree of freedom (`n` an integer or one per degree of freedom)
its points have `wⱼ = exp(i(θ⁰ⱼ + θⱼ + δθⱼ(θ)))`, with `θ⁰ = -i log W(z0)`
(complex, so that `|wⱼ|` is that of `z0`); the phase-space points come from
[`from_eigenfunctions`](@ref). One turn of `M` advances the angles by
`φⱼ(θ) = -i log(wⱼ(M(z)) / wⱼ)`. Its mean over the grid is the rotation vector
`ω`, and its Fourier harmonics `k ≠ 0` give the new deformation
`δθₖ = φₖ / (exp(i k·ω) - 1)`, shifted so that the torus still passes through
`z0`. On an exact invariant torus `δθ` is a fixed point of this iteration.

Each of the `iterations` iterations costs one evaluation of `M` per grid
point. `residuals[m]` is the root mean square change of `δθ` in iteration
`m`, `NaN` from the iteration where a point of the torus is lost (Newton fails
or `M(z)` is not finite); `bound` is passed to `from_eigenfunctions`.

Returns `metric`, the smallest residual `C = minₘ residuals[m]` (`Inf` when
the first iteration already fails), the `residuals`, the `tunes` `ω/2π`
measured on the torus of that best iteration, and the `iteration` at which it
is reached (0 if none). On a regular orbit the iteration converges and `C`
falls to the rounding level; near a resonance the denominators
`exp(i k·ω) - 1` are small, and in a chaotic layer there is no torus, so there
it stalls at a larger value or fails. `C` measures how well the iteration
converges on the grid, not how accurate the torus is: the tunes are limited by
the resolution of the grid, and a finer grid (larger `n`) improves them.

`W` only parametrises the torus, so it need not be accurate: the torus found
is that of `M`, with the tunes of `M`, wherever `W` is still invertible. Far
from the origin it may not be (a truncated Taylor series beyond its
convergence radius), and the iteration then fails although the orbit is
regular.

# Examples

```julia-repl
julia> f = henon_map_4d(0.282, 0.6135);

julia> W = eigenfunction_map(koopman_analysis(TaylorMap(f, 4, 7)));

julia> z0 = [0.1, 0.0, 0.1, 0.0];

julia> c = convergence_metric(f, W, z0);

julia> c.metric, c.iteration
(1.528525824696837e-11, 5)

julia> o = orbit(f, z0, 4096);

julia> c.tunes - [tune_naff(o, 1), tune_naff(o, 2)]              # 17 angles
2-element Vector{Float64}:
 -9.282598245619056e-9
  5.848679651698774e-9

julia> convergence_metric(f, W, z0; n=33).tunes - [tune_naff(o, 1), tune_naff(o, 2)]
2-element Vector{Float64}:
 -4.622968674539152e-13
  2.7650104428289524e-13

julia> convergence_metric(f, W, [-0.205, 0.0, 0.2, 0.0]).metric   # next to νx + 6νy = 4
0.18074357057787516
```
"""
function convergence_metric(M, W::EigenfunctionMap, z0::AbstractVector; n=17,
                            iterations::Integer=20, bound::Real=Inf)
    nd = size(W.C, 1)
    ns = n isa Integer ? ntuple(_ -> Int(n), nd) : Tuple(Int.(collect(n)))
    length(ns) == nd || throw(DimensionMismatch("n must give one grid size per degree of freedom"))
    all(>=(1), ns) || throw(ArgumentError("the grid sizes must be positive"))
    iterations >= 1 || throw(ArgumentError("iterations must be positive"))
    return _convergence_metric(M, W, z0, ns, Int(iterations), bound)
end

# The iteration, specialised on the number of degrees of freedom N.
function _convergence_metric(M, W::EigenfunctionMap, z0, ns::NTuple{N,Int}, iterations::Int,
                             bound) where N
    # harmonics 0, 1, …, -1 of each angle (an odd n has no Nyquist term)
    harmonics = ntuple(d -> [mod(i + ns[d] ÷ 2, ns[d]) - ns[d] ÷ 2 for i in 0:ns[d]-1], N)
    angles = ntuple(d -> 2π .* (0:ns[d]-1) ./ ns[d], N)
    E = ntuple(d -> [cis(-k * a) / ns[d] for k in harmonics[d], a in angles[d]], N)   # to Fourier coefficients
    Einv = ntuple(d -> [cis(k * a) for a in angles[d], k in harmonics[d]], N)         # and back
    grid = CartesianIndices(ns)
    μ = 2π .* W.tunes
    θ0 = -im .* log.(W(z0))
    δθ = [zeros(ComplexF64, ns) for _ in 1:N]
    φ = [zeros(ComplexF64, ns) for _ in 1:N]
    points = Array{Vector{Float64},N}(undef, ns)
    residuals = fill(NaN, iterations)
    best = fill(NaN, N)
    w = zeros(ComplexF64, N)
    divisor = zeros(ComplexF64, ns)
    for m in 1:iterations
        lost = false
        for I in grid
            for j in 1:N
                w[j] = cis(θ0[j] + angles[j][I[j]] + δθ[j][I])                         # the current torus
            end
            z, found = from_eigenfunctions(W, w; guess=isassigned(points, I) ? points[I] : nothing,
                                           bound=bound)
            found || (lost = true; break)
            points[I] = z
            wnext = W(M(z))
            all(isfinite, wnext) || (lost = true; break)
            for j in 1:N
                φ[j][I] = μ[j] - im * log(wnext[j] / w[j] * cis(-μ[j]))                # phase advance of one turn
            end
        end
        lost && break
        ω = [real(sum(φ[j])) / length(grid) for j in 1:N]                              # the rotation vector
        for I in grid                                                                  # 1 / (exp(i k·ω) - 1)
            kω, zero_k = 0.0, true
            for d in 1:N
                k = harmonics[d][I[d]]
                kω += k * ω[d]
                zero_k &= k == 0
            end
            divisor[I] = zero_k ? zero(ComplexF64) : 1 / (cis(kω) - 1)
        end
        change = 0.0
        for j in 1:N
            c = _transform_grid(φ[j], E) .* divisor                                    # the new deformation
            new = _transform_grid(c, Einv)
            new .-= new[1]                                                             # the torus passes through z0
            change += sum(abs2, new - δθ[j])
            δθ[j] = new
        end
        residuals[m] = sqrt(change / length(grid))
        isfinite(residuals[m]) || break
        (m == 1 || residuals[m] < minimum(view(residuals, 1:m-1))) && (best = ω)       # ω of the torus before this update
    end
    finite = findall(isfinite, residuals)
    isempty(finite) && return (metric=Inf, residuals=residuals, tunes=best ./ 2π, iteration=0)
    k = finite[argmin(residuals[finite])]
    return (metric=residuals[k], residuals=residuals, tunes=best ./ 2π, iteration=k)
end

convergence_metric(M, ka::KoopmanAnalysis, z0::AbstractVector; kwargs...) =
    convergence_metric(M, eigenfunction_map(ka), z0; kwargs...)
