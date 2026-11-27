# Tracking-based reference tools: orbits, NAFF, invariant quality.

"""
    orbit(M, x0, nturns) -> Matrix

Iterate the map `M` (any callable, for example a model function or a
[`TaylorMap`](@ref)) from `x0`. Row `i` of the result is the point after
`i - 1` turns, so the matrix has `nturns + 1` rows.
"""
function orbit(M, x0::AbstractVector, nturns::Integer)
    x = collect(float.(x0))
    out = Matrix{eltype(x)}(undef, nturns + 1, length(x))
    out[1, :] = x
    for i in 1:nturns
        x = M(x)
        out[i+1, :] = x
    end
    return out
end

function _spectrum_amplitude(s::AbstractVector{<:Number}, w::Vector{Float64}, ν::Real)
    acc = zero(ComplexF64)
    @inbounds for k in eachindex(s)
        acc += s[k] * w[k] * cis(-2π * ν * (k - 1))
    end
    return abs(acc)
end

"""
    naff(signal; window=2) -> Float64

Fundamental frequency of a turn-by-turn signal by numerical analysis of the
fundamental frequency: the maximum of the Hann-windowed (power `window`)
Fourier amplitude, refined beyond the FFT resolution. A complex signal
`∝ exp(2πi ν n)` returns `ν` in `(-1/2, 1/2]`; a real signal returns `ν` in
`[0, 1/2]`. The mean is removed first. The cost is `O(n²)` in the signal
length `n`.
"""
function naff(signal::AbstractVector{<:Number}; window::Integer=2)
    n = length(signal)
    n >= 8 || throw(ArgumentError("signal too short"))
    s = signal .- sum(signal) / n
    w = [(sin(π * (k - 0.5) / n))^(2 * window) for k in 1:n]
    grid = eltype(s) <: Real ? (0:n÷2) ./ n : (-(n ÷ 2)+1:n÷2) ./ n
    best, νbest = -1.0, 0.0
    for ν in grid
        a = _spectrum_amplitude(s, w, ν)
        a > best && ((best, νbest) = (a, ν))
    end
    # golden-section refinement inside the main lobe
    lo, hi = νbest - 1 / n, νbest + 1 / n
    φ = (sqrt(5) - 1) / 2
    c, d = hi - φ * (hi - lo), lo + φ * (hi - lo)
    fc, fd = _spectrum_amplitude(s, w, c), _spectrum_amplitude(s, w, d)
    while hi - lo > 1e-15
        if fc > fd
            hi, d, fd = d, c, fc
            c = hi - φ * (hi - lo)
            fc = _spectrum_amplitude(s, w, c)
        else
            lo, c, fc = c, d, fd
            d = lo + φ * (hi - lo)
            fd = _spectrum_amplitude(s, w, d)
        end
    end
    return (lo + hi) / 2
end

"""
    tune_naff(orbit, plane=1; window=2) -> Float64
    tune_naff(orbit, n::LinearNormalization, plane=1; window=2)

Tune of one plane from a tracked orbit (rows are turns), using the signal
`x - i p` of that plane, or the linear normal coordinate when a normalisation
is given (recommended for lattices, where `x - i p` is not a pure rotation).
The sign follows the convention of [`LinearNormalization`](@ref).
"""
function tune_naff(orbit::AbstractMatrix, plane::Integer=1; window::Integer=2)
    return naff(complex.(orbit[:, 2plane-1], -orbit[:, 2plane]); window=window)
end

function tune_naff(orbit::AbstractMatrix, n::LinearNormalization, plane::Integer=1; window::Integer=2)
    row = n.Vinv[2plane-1, :]
    return naff([sum(row[k] * orbit[i, k] for k in eachindex(row)) for i in axes(orbit, 1)];
                window=window)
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
