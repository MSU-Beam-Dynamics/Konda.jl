# Tracking-based reference tools: orbits, NAFF, invariant quality.

"""
    orbit(M, x0, nturns; bound=nothing) -> Matrix

Iterate the map `M` (any callable, for example a model function or a
[`TaylorMap`](@ref)) from `x0`. Row `i` of the result is the point after
`i - 1` turns, so the matrix has `nturns + 1` rows.

With a `bound` (a number, `Inf` included), tracking stops at the first turn
whose point is not finite or has a coordinate beyond `bound` in absolute value,
the test of [`survives`](@ref), and that point is left out: an orbit with fewer
than `nturns + 1` rows was lost after `size(o, 1) - 1` turns. Without a bound
every turn is kept, and the rows after a loss hold `Inf` or `NaN`.

# Examples

```julia-repl
julia> f = henon_map(0.205);

julia> size(orbit(f, [0.3, 0.0], 1000; bound=1.0))         # stays
(1001, 2)

julia> o = orbit(f, [0.66, 0.0], 1000; bound=1.0);

julia> size(o, 1) - 1                                       # lost after 37 turns
37

julia> maximum(abs, o), maximum(abs, f(o[end, :]))          # the next turn leaves the bound
(0.9487466838174565, 1.0021535379016082)

julia> count(isnan, orbit(f, [0.66, 0.0], 1000))            # no bound: NaN after the overflow
1845
```
"""
function orbit(M, x0::AbstractVector, nturns::Integer; bound::Union{Nothing,Real}=nothing)
    x = collect(float.(x0))
    out = Matrix{eltype(x)}(undef, nturns + 1, length(x))
    out[1, :] = x
    for i in 1:nturns
        x = M(x)
        if bound !== nothing && !(all(isfinite, x) && maximum(abs, x) <= bound)
            return out[1:i, :]                   # lost on turn i: turns 0, …, i - 1
        end
        out[i+1, :] = x
    end
    return out
end

# Fourier power and its first two derivatives in FFT-bin units, omitting
# factors 2π from each derivative. Centring time changes only the phase.
function _peak_moments(x, ν)
    n = length(x)
    step = cis(-2π * ν)
    a = b = c = phase = zero(ComplexF64)
    @inbounds for k in 0:n-1
        # Restart periodically to limit drift in the oscillator.
        phase = k % 64 == 0 ? cis(-2π * ν * k) : phase * step
        t = (k - (n - 1) / 2) / n
        z = x[k+1] * phase
        a += z
        b += t * z
        c += t * t * z
    end
    return abs2(a), imag(conj(a) * b), abs2(b) - real(conj(a) * c)
end

function _refine_peak(x, νbest)
    n = length(x)
    ν = νbest
    power = 0.0
    for _ in 1:8
        p, slope, curvature = _peak_moments(x, ν)
        (curvature < 0 && p >= power * (1 - 1e-12)) || break
        δ = slope / (2π * n * curvature)
        abs(δ) <= 2eps(Float64) && return ν
        ν -= δ
        abs(ν - νbest) <= 1 / n || break
        power = p
    end
    # A flat or overlapping peak can defeat Newton iteration.
    amplitude(v) = first(_peak_moments(x, v))
    lo, hi = νbest - 1 / n, νbest + 1 / n
    φ = (sqrt(5) - 1) / 2
    c, d = hi - φ * (hi - lo), lo + φ * (hi - lo)
    fc, fd = amplitude(c), amplitude(d)
    while hi - lo > 1e-15
        if fc > fd
            hi, d, fd = d, c, fc
            c = hi - φ * (hi - lo)
            fc = amplitude(c)
        else
            lo, c, fc = c, d, fd
            d = lo + φ * (hi - lo)
            fd = amplitude(d)
        end
    end
    # Power rounds to a plateau near the maximum. Use its slope once
    # more to recover the precision lost in comparing nearly equal values.
    ν = (lo + hi) / 2
    _, slope, curvature = _peak_moments(x, ν)
    if curvature < 0
        δ = slope / (2π * n * curvature)
        abs(δ) < 1e-5 / n && return ν - δ
    end
    return ν
end

# In-place radix-2 FFT, a[m+1] ← Σₖ a[k+1] exp(-2πi m k / n), for n a power of two.
function _fft!(a::Vector{ComplexF64})
    n = length(a)
    j = 0
    for i in 1:n-1                                   # bit-reversal permutation
        bit = n >> 1
        while j & bit != 0
            j ⊻= bit
            bit >>= 1
        end
        j |= bit
        i < j && ((a[i+1], a[j+1]) = (a[j+1], a[i+1]))
    end
    len = 2
    while len <= n
        half = len >> 1
        for k in 0:half-1
            t = cis(-2π * k / len)
            @inbounds for s in 0:len:n-1
                u, v = a[s+k+1], a[s+k+half+1] * t
                a[s+k+1], a[s+k+half+1] = u + v, u - v
            end
        end
        len <<= 1
    end
    return a
end

# |Σₖ x[k+1] exp(-2πi m k / n)| for m = 0, …, n - 1: the Fourier amplitudes on
# the grid of naff, by FFT; for n not a power of two by Bluestein's algorithm,
# m k = (m² + k² - (m - k)²) / 2, which turns the transform into a convolution
# with the chirp exp(πi j² / n), done by FFTs of a power-of-two length.
function _dft_amplitudes(x::Vector{ComplexF64})
    n = length(x)
    ispow2(n) && return abs.(_fft!(copy(x)))
    L = nextpow(2, 2n - 1)
    chirp = [cis(π * mod(j * j, 2n) / n) for j in 0:n-1]
    a = zeros(ComplexF64, L)
    b = zeros(ComplexF64, L)
    for k in 1:n
        a[k] = x[k] * conj(chirp[k])
        b[k] = chirp[k]
        k > 1 && (b[L-k+2] = chirp[k])
    end
    c = _fft!(a) .* _fft!(b)
    return abs.(_fft!(conj!(c)))[1:n] ./ L              # |inverse FFT| = |FFT of the conjugate| / L
end

"""
    naff(signal; window=2) -> Float64

Fundamental frequency of a turn-by-turn signal by numerical analysis of the
fundamental frequency: the maximum of the Hann-windowed (power `window`)
Fourier amplitude, refined beyond the FFT resolution. A complex signal
`∝ exp(2πi ν n)` returns `ν` in `(-1/2, 1/2]`; a real signal returns `ν` in
`[0, 1/2]`. The mean is removed first. The maximum is found by FFT on the grid
`ν = m/n` and refined by Newton iteration on the Fourier power, with a golden-section
fallback. A constant signal has no tune and returns NaN.
"""
function naff(signal::AbstractVector{<:Number}; window::Integer=2)
    n = length(signal)
    n >= 8 || throw(ArgumentError("signal too short"))
    all(==(first(signal)), signal) && return NaN
    μ = sum(signal) / n
    x = ComplexF64[(v - μ) * sin(π * (k - 0.5) / n)^(2 * window)
                   for (k, v) in enumerate(signal)]
    ms = eltype(signal) <: Real ? (0:n÷2) : (-((n - 1) ÷ 2):n÷2)
    amp = _dft_amplitudes(x)
    m = argmax(m -> amp[mod(m, n) + 1], ms)
    ν = _wrap_tune(_refine_peak(x, m / n))
    return eltype(signal) <: Real ? abs(ν) : ν
end

"""
    tune_naff(orbit, plane=1; window=2) -> Float64
    tune_naff(orbit, planes; window=2) -> Vector{Float64}
    tune_naff(orbit, n::LinearNormalization, plane=1; window=2)
    tune_naff(orbit, n::LinearNormalization, planes; window=2)

Tune of one plane from a tracked orbit (rows are turns), using the signal
`x - i p` of that plane, or the linear normal coordinate when a normalisation
is given (recommended for lattices, where `x - i p` is not a pure rotation).
The sign follows the convention of [`LinearNormalization`](@ref): tunes are in
`(-1/2, 1/2]`. With a collection of `planes`, for example `1:2`, the tunes of
those planes; `1:size(orbit, 2) ÷ 2` gives all of them. Compare tunes with
[`tune_difference`](@ref), which takes care of the wrapping modulo 1.

# Examples

```julia-repl
julia> o = orbit(henon_map_4d(0.282, 0.6135), [0.1, 0.0, 0.1, 0.0], 4096);

julia> tune_naff(o, 1:2)
2-element Vector{Float64}:
  0.2838251441041643
 -0.38658633147157323
```
"""
function tune_naff(orbit::AbstractMatrix, plane::Integer=1; window::Integer=2)
    return naff([complex(orbit[i, 2plane-1], -orbit[i, 2plane]) for i in axes(orbit, 1)]; window=window)
end

function tune_naff(orbit::AbstractMatrix, n::LinearNormalization, plane::Integer=1; window::Integer=2)
    row = n.Vinv[2plane-1, :]
    return naff([sum(row[k] * orbit[i, k] for k in eachindex(row)) for i in axes(orbit, 1)];
                window=window)
end

const _Planes = Union{AbstractVector{<:Integer},Tuple{Vararg{Integer}}}

tune_naff(orbit::AbstractMatrix, planes::_Planes; window::Integer=2) =
    [tune_naff(orbit, j; window=window) for j in planes]

tune_naff(orbit::AbstractMatrix, n::LinearNormalization, planes::_Planes; window::Integer=2) =
    [tune_naff(orbit, n, j; window=window) for j in planes]

"""
    tune_difference(a, b=0)

The difference `a - b` of two tunes, or of two vectors of tunes element by
element, reduced to `(-1/2, 1/2]`. Tunes are defined modulo 1, so `0.999` and
`0.001` are `0.002` apart, not `0.998`, and NAFF can return a tune near `±1/2`
on either side. With one argument, the signed distance of `a` from the nearest
integer: for a resonance combination `m ⋅ ν`, the distance from the resonance
`m ⋅ ν = n`.

# Examples

```julia-repl
julia> tune_difference(0.999, 0.001)
-0.0020000000000000018

julia> tune_difference([0.28, -0.39], [0.27, 0.6])
2-element Vector{Float64}:
 0.010000000000000009
 0.010000000000000009

julia> tune_difference(0.18 + 2 * 0.405)          # 0.01 below νx + 2νy = 1
-0.010000000000000009
```
"""
tune_difference(a, b=0) = _wrap_tune.(a .- b)

_wrap_tune(d::Real) = d - ceil(d - 1 / 2)           # into (-1/2, 1/2]

# tag of the dual numbers that carry the tangent vector in lyapunov_exponent
struct _TangentTag end

"""
    lyapunov_exponent(M, x0, turns; bound=Inf, direction=nothing)

The finite-time Lyapunov exponent of the orbit of the map `M` from `x0`: the
growth of a tangent vector `v`, `log(|DMⁿ(x0) v| / |v|) / n` per turn, after
`n = turns` turns (a number), or after every `n` in a collection `turns` from a
single pass (a vector). The tangent vector `direction`, by default with all
components equal, is carried along the orbit by the tangent map (dual numbers,
as in ForwardDiff) and renormalised every turn, so it does not overflow; after a
few turns it points along the most unstable direction, and the exponent is the
largest one.

On a regular orbit, on a torus, a tangent vector grows only linearly, from the
shear of the tori, so the exponent falls like `log(n)/n`. On a chaotic orbit it
levels off at a positive value. An orbit that is lost (not finite, or a
coordinate beyond `bound`, as in [`survives`](@ref)) gives `NaN` from the turn it
is lost on.

# Examples

```julia-repl
julia> f = henon_map(0.205);

julia> lyapunov_exponent(f, [0.3, 0.0], [10^2, 10^3, 10^4])      # regular: about log(n)/n
3-element Vector{Float64}:
 0.02366527305427977
 0.002542302435584031
 0.0005749738097752183

julia> lyapunov_exponent(f, [0.632, 0.0], [10^2, 10^3, 10^4])    # chaotic, near the separatrix
3-element Vector{Float64}:
 0.056623412591513204
 0.021218122190731607
 0.021453992498770266

julia> lyapunov_exponent(z -> [2z[1] + z[2], z[1] + z[2]], [1.0, 0.0], 50), log((3 + sqrt(5)) / 2)
(0.9618813435032244, 0.9624236501192069)
```
"""
function lyapunov_exponent(M, x0::AbstractVector, turns; bound::Real=Inf, direction=nothing)
    ns = turns isa Integer ? [Int(turns)] : collect(Int, turns)
    all(>=(1), ns) || throw(ArgumentError("turns must be positive"))
    x = collect(float.(x0))
    v = direction === nothing ? fill(1 / sqrt(length(x)), length(x)) : collect(float.(direction))
    length(v) == length(x) || throw(DimensionMismatch("direction needs $(length(x)) components"))
    v ./= norm(v)
    out = fill(NaN, length(ns))
    order = sortperm(ns)
    s, k = 0.0, 1
    for n in 1:maximum(ns; init=0)
        y = M(ForwardDiff.Dual{_TangentTag}.(x, v))
        x = ForwardDiff.value.(y)
        w = ForwardDiff.partials.(y, 1)
        (all(isfinite, x) && maximum(abs, x) <= bound && all(isfinite, w)) || break
        a = norm(w)
        s += log(a)
        v = w ./ a
        while k <= length(order) && ns[order[k]] == n
            out[order[k]] = s / n
            k += 1
        end
    end
    return turns isa Integer ? out[1] : out
end

"""
    invariant_fluctuation(f, orbit) -> Float64

Relative fluctuation `std(|f|) / mean(|f|)` of the observable `f` along an
orbit (rows are turns). It vanishes for an exact invariant, and is the basic
figure of merit of an approximate one.
"""
function invariant_fluctuation(f, orbit::AbstractMatrix)
    v = [abs(f(view(orbit, i, :))) for i in axes(orbit, 1)]
    μ = sum(v) / length(v)
    return sqrt(sum(abs2, v .- μ) / length(v)) / μ
end

"""
    survives(M, x0, nturns; bound=Inf) -> Bool

Whether the orbit of the map `M` from `x0` stays finite, with every coordinate
within `bound` in absolute value, for `nturns` turns. The images `M(x0)`,
`M(M(x0))`, … are tested, not `x0` itself. Nothing is stored, so this is the
cheap test to run on many starting points before [`orbit`](@ref) or NAFF.

With the default `bound = Inf` only overflow counts as a loss. An orbit of a
polynomial map that leaves the stable region overflows a few turns later, so a
finite `bound` changes little but stops earlier.

# Examples

```julia-repl
julia> f = henon_map(0.205);

julia> survives(f, [0.3, 0.0], 10^4)
true

julia> survives(f, [0.7, 0.0], 10^4)
false
```
"""
function survives(M, x0::AbstractVector, nturns::Integer; bound::Real=Inf)
    x = float.(x0)
    for _ in 1:nturns
        x = M(x)
        (all(isfinite, x) && maximum(abs, x) <= bound) || return false
    end
    return true
end

"""
    dynamic_aperture(M, direction; rmax, nturns=5000, bound=Inf, steps=120,
                     bisections=14) -> Float64

The dynamic aperture of the map `M` along the ray of starting points
`r * direction`: the amplitude `r` up to which they survive `nturns` turns
([`survives`](@ref), with `bound`). The amplitudes `rmax/steps, 2rmax/steps, …,
rmax` are tracked in turn; between the first one lost and the one before it,
`bisections` bisections then locate the edge to `rmax / steps / 2^bisections`.
The result is the last amplitude that survived, or `rmax` if none was lost.

This is the first loss along the ray: stable islands beyond it do not count,
and neither do losses between two tested amplitudes. Where the edge is
fractal, the bisection finds one edge in the bracket, and the result can move
with `rmax` and `steps` by more than the stated accuracy. With a unit `direction`,
`r` is the distance from the origin (the fixed point). A degree of freedom
left at rest stays at rest in maps such as `henon_map_4d`; give `direction` a
small component in it to test the coupled motion.

# Examples

```julia-repl
julia> f = henon_map_4d(0.282, 0.6135);

julia> d = [1, 0, 1, 0] ./ sqrt(2);

julia> r = dynamic_aperture(f, d; rmax=1.0)
0.45426381429036455

julia> survives(f, r .* d, 5000)
true
```
"""
function dynamic_aperture(M, direction::AbstractVector; rmax::Real, nturns::Integer=5000,
                          bound::Real=Inf, steps::Integer=120, bisections::Integer=14)
    rmax > 0 || throw(ArgumentError("rmax must be positive"))
    steps >= 1 || throw(ArgumentError("steps must be positive"))
    d = collect(float.(direction))
    kept(r) = survives(M, r .* d, nturns; bound=bound)
    rs = range(0, rmax; length=steps + 1)[2:end]
    k = findfirst(!kept, rs)
    k === nothing && return float(rmax)
    lo, hi = k == 1 ? 0.0 : rs[k-1], rs[k]
    for _ in 1:bisections
        mid = (lo + hi) / 2
        kept(mid) ? (lo = mid) : (hi = mid)
    end
    return lo
end
