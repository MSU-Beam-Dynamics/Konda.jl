# Standard model maps. Each constructor returns a function of the phase-space
# vector that works on numbers and on PolySeries polynomials alike, so it can
# be tracked directly or expanded with `TaylorMap(f, nv, order)`.

"""
    henon_map(ν)

The area-preserving Hénon map, a thin sextupole kick followed by a rotation
with tune `ν`: `(x, p) ↦ R(2πν) (x, p - x²)`.
"""
function henon_map(ν::Real)
    s, c = sincos(2π * ν)
    return function (z)
        x, p = z[1], z[2] - z[1] * z[1]
        return [c * x + s * p, -s * x + c * p]
    end
end

"""
    henon_map_4d(νx, νy)

The 4-D Hénon map: the thin sextupole kick `px -= x² - y²`, `py += 2xy`,
followed by rotations with tunes `νx` and `νy`.
"""
function henon_map_4d(νx::Real, νy::Real)
    sx, cx = sincos(2π * νx)
    sy, cy = sincos(2π * νy)
    return function (z)
        x, y = z[1], z[3]
        px = z[2] - (x * x - y * y)
        py = z[4] + 2 * (x * y)
        return [cx * x + sx * px, -sx * x + cx * px, cy * y + sy * py, -sy * y + cy * py]
    end
end

"""
    sextupole_octupole_map(ν, κ)

A thin kick with sextupole strength `κ` and unit octupole strength, followed by
a rotation with tune `ν`: `(q, p) ↦ R(2πν) (q, p + κ q² + q³)`, with
`R(μ) = [cos μ  sin μ; -sin μ  cos μ]`. Close to the third-order resonance, at
`ν = 1/3 + 0.01` and `κ = 0.1`, it has a chain of three islands whose unstable
period-3 points lie at a radius of about 0.38.
"""
function sextupole_octupole_map(ν::Real, κ::Real)
    s, c = sincos(2π * ν)
    return function (z)
        q = z[1]
        p = z[2] + κ * (q * q) + q * q * q
        return [c * q + s * p, -s * q + c * p]
    end
end

"""
    cubic_map(a=1)

The cubic (thin-octupole) map in McMillan form, `(q, p) ↦ (p, -q + a p + p³)`.
"""
cubic_map(a::Real=1) = z -> [z[2], -z[1] + a * z[2] + z[2] * z[2] * z[2]]

"""
    mcmillan_map(a, b)

The integrable McMillan map `(x, p) ↦ (p, -x + a p / (1 + b p²))`, with the
invariant [`mcmillan_invariant`](@ref).
"""
mcmillan_map(a::Real, b::Real) = z -> [z[2], -z[1] + a * z[2] / (1 + b * (z[2] * z[2]))]

"""
    mcmillan_invariant(a, b)

Invariant `K = x² + p² - a x p + b x² p²` of [`mcmillan_map`](@ref).
"""
mcmillan_invariant(a::Real, b::Real) =
    z -> z[1]^2 + z[2]^2 - a * z[1] * z[2] + b * z[1]^2 * z[2]^2

"""
    mcmillan_map_4d(a, b)

The axially symmetric 4-D McMillan map on `(x, px, y, py)`,
`(x, px, y, py) ↦ (px, -x + a px/(1 + b r²), py, -y + a py/(1 + b r²))` with
`r² = px² + py²`. It is integrable, with [`mcmillan_invariants_4d`](@ref).
"""
function mcmillan_map_4d(a::Real, b::Real)
    return function (z)
        d = 1 + b * (z[2] * z[2] + z[4] * z[4])
        return [z[2], -z[1] + a * z[2] / d, z[4], -z[3] + a * z[4] / d]
    end
end

"""
    mcmillan_invariants_4d(a, b) -> (K₁, K₂)

The two invariants in involution of [`mcmillan_map_4d`](@ref):
`K₁ = x² + y² + px² + py² - a (x px + y py) + b (x px + y py)²` and the angular
momentum `K₂ = x py - y px`.
"""
function mcmillan_invariants_4d(a::Real, b::Real)
    K1 = z -> begin
        s = z[1] * z[2] + z[3] * z[4]
        z[1]^2 + z[3]^2 + z[2]^2 + z[4]^2 - a * s + b * s^2
    end
    K2 = z -> z[1] * z[4] - z[3] * z[2]
    return K1, K2
end


