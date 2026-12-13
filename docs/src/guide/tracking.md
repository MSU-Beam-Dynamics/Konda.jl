# Tracking, NAFF and EDMD

Konda includes the reference tools needed to check an analysis against the
map itself: tracking, survival and dynamic aperture, frequency analysis and
frequency maps, Lyapunov exponents, an invariance measure, a Koopman matrix
fitted to tracking data, and invariants fitted to the map by least squares.

## Tracking

[`orbit`](@ref) iterates any callable map, the exact model function, a
[`TaylorMap`](@ref) or a lattice's [`transverse_map`](@ref), and returns the
points as the rows of a matrix (`nturns + 1` rows, the first being the
starting point):

```@example track
using Konda
f = henon_map(0.215)
orb = orbit(f, [0.2, 0.0], 4096)
size(orb)
```

A particle that leaves the finite numbers produces `NaN` rows; the plotting
functions drop them, and [`amplitude_scan`](@ref) reports the point as lost.
With `bound`, tracking stops instead at the first turn whose point has a
coordinate beyond it (or is not finite), the test of [`survives`](@ref), and
the matrix holds only the turns before the loss:

```@example track
size(orbit(f, [0.7, 0.0], 1000; bound = 1.0))
```

The particle from ``x = 0.7`` leaves ``|x|, |p| \le 1`` after 18 turns.
[`orbit_view`](@ref) and [`poincare_section`](@ref) (see
[Plotting](@ref)) show the orbits of maps with two or more degrees of freedom
in three dimensions and on a surface of section.

## Survival and dynamic aperture

[`survives`](@ref)`(M, x0, nturns; bound)` tracks without storing the orbit and
tells whether every coordinate stays finite and within `bound` for `nturns`
turns. It is the test to run on a grid of starting points before spending
[`orbit`](@ref) and NAFF on the ones that stay:

```@example track
survives(f, [0.2, 0.0], 10^4), survives(f, [0.8, 0.0], 10^4)
```

[`dynamic_aperture`](@ref)`(M, direction; rmax, nturns = 5000)` scans the
starting points `r * direction` for `r` up to `rmax` in 120 steps and bisects
between the first one lost and the one before it:

```@example track
dynamic_aperture(f, [1, 0]; rmax = 1.0), dynamic_aperture(f, [0, 1]; rmax = 1.0)
```

The result is the first loss along the ray. Near a fractal edge it can move
with `rmax`, `steps` and `nturns` by more than the bisection accuracy.

## Frequencies: NAFF

[`naff`](@ref) finds the fundamental frequency of a turn-by-turn signal: the
maximum of its Hann-windowed Fourier amplitude, refined beyond the FFT
resolution. A complex signal ``\propto e^{2\pi i\nu t}`` gives ``\nu`` in
``(-1/2, 1/2]``; a real one gives ``|\nu|``.

[`tune_naff`](@ref) applies it to one plane of an orbit, using the complex
signal ``x - ip``. For a lattice, where ``x - ip`` is not a pure rotation, pass
the linear normalisation so that the linear normal coordinate is used instead:

```@example track
ka = koopman_analysis(TaylorMap(f, 2, 9))
tune_naff(orb), tune_naff(orb, ka.normalization, 1)
```

With a collection of planes, `tune_naff(orbit, 1:2)` returns the tunes of
those planes. Tunes are defined modulo 1, and NAFF may return a tune near
``\pm 1/2`` on either side, so compare tunes with [`tune_difference`](@ref),
which reduces a difference to ``(-1/2, 1/2]``. Here the vertical tune 0.6135 is
returned as ``-0.3865``, and the plain difference is off by one:

```@example track
F = henon_map_4d(0.282, 0.6135)
ν4 = tune_naff(orbit(F, [0.1, 0.0, 0.1, 0.0], 4096), 1:2)
ν4, tune_difference(ν4, [0.282, 0.6135]), ν4 .- [0.282, 0.6135]
```

With one argument `tune_difference(m ⋅ ν)` is the signed distance of a resonance
combination from the nearest integer, that is from the resonance ``\mathbf
m\cdot\boldsymbol\nu = n``.

NAFF costs ``O(T\log T)`` in the number of turns ``T``: an FFT, then a few
Newton steps of ``O(T)`` each to refine the peak. With the Hann window its
accuracy improves quickly with ``T``. On a regular orbit like this one,
NAFF on 64 turns and the Koopman tune averaged over the same 64 turns are both
accurate to about ``10^{-8}``; the Koopman tune from the starting point alone
needs no tracking at all:

```@example track
ν = tune_naff(orb)
x0 = orb[1, :]
tune_naff(orb[1:65, :]) - ν, tune(ka, 1, orb[1:64, :]) - ν, tune(ka, 1, x0) - ν
```

## Frequency maps

[`frequency_map`](@ref)`(M, points; nturns)` is frequency map analysis: each
starting point is tracked for `nturns` turns, the tunes of all planes are taken
by NAFF on the first and on the second half of the orbit, and their change
``|\Delta\boldsymbol\nu|`` is recorded as ``\log_{10}|\Delta\boldsymbol\nu|``. On
a torus the tunes are constant and ``|\Delta\boldsymbol\nu|`` falls fast with the
number of turns; near a resonance and in a chaotic layer the tunes drift. The
result keeps the shape of `points`, here a grid of starting points
``(x, 0, y, 0)``; points lost within `survival` turns (or within `nturns`) are
`NaN`:

```@example track
fm = frequency_map(F, [[x, 0.0, y, 0.0] for x in -0.3:0.1:0.3, y in 0.05:0.1:0.45];
                   nturns = 1024, bound = 5.0, survival = 5000)
```

```@example track
round.(fm.diffusion; digits = 1)
```

`fm.tunes[i, j, :]` are the tunes from the first half of the orbit. A stationary
plane such as ``y = p_y = 0`` has a `NaN` tune and contributes nothing to
diffusion. If every plane is stationary, diffusion is undefined (`NaN`).
Small tune changes within an invariant plane give no information about
stability transverse to it. Use `lyapunov_exponent` with a transverse
`direction` to probe that stability. [`plot`](@ref plotting-frequency-maps) draws the map over
the starting points and in the tune plane, with the resonance lines.

## Lyapunov exponents

[`lyapunov_exponent`](@ref)`(M, x0, turns)` carries a tangent vector along the
orbit with the tangent map of `M` (dual numbers, so any Julia function works)
and returns its growth per turn, ``\log(|DM^n v|/|v|)/n``. On a torus a tangent
vector grows only linearly and the exponent falls like ``\log(n)/n``; on a
chaotic orbit it levels off at a positive value. A vector of turns gives the
exponent after each of them from a single pass:

```@example track
ns = [10^2, 10^3, 10^4]
lyapunov_exponent(f, [0.2, 0.0], ns), log.(ns) ./ ns
```

```@example track
survives(f, [0.63, 0.0], 10^4), lyapunov_exponent(f, [0.63, 0.0], ns)
```

The orbit from ``x = 0.63`` survives ``10^4`` turns, but its exponent stays
about ten times that of a regular orbit: it lies in the chaotic layer at the
edge of the stable region, and it is lost before ``10^5`` turns, where the
exponent becomes `NaN`. `bound` declares an orbit lost as in
[`survives`](@ref), and `direction` sets the first tangent vector.

## Invariance: `invariant_fluctuation`

[`invariant_fluctuation`](@ref)`(f, orbit)` is ``\mathrm{std}(|f|)/\mathrm{mean}(|f|)``
along the orbit. It is zero for an exact invariant and is the basic figure of
merit of an approximate one. Any function of the phase-space point works:

```@example track
invariant_fluctuation(eigenfunction(ka, 1), orb),
invariant_fluctuation(x -> x[1]^2 + x[2]^2, orb)
```

## A data-driven Koopman matrix: EDMD

[`edmd_matrix`](@ref)`(basis, X, Y)` fits the Koopman matrix by least squares
to snapshot pairs, where row `i` of `Y` is the image of row `i` of `X`. It uses
the same basis and the same convention as [`koopman_matrix`](@ref), so the two
can be compared entry by entry.

```@example track
b = MonomialBasis(2, 4)
grid = range(-0.3, 0.3; length = 15)
X = reduce(vcat, ([x p] for x in grid for p in grid))              # 225 starting points
Y = reduce(vcat, (permutedims(f(X[i, :])) for i in axes(X, 1)))    # their images
Ke = edmd_matrix(b, X, Y)
Kt = koopman_matrix(TaylorMap(f, 2, 4))
maximum(abs, Ke[1:6, :] - Kt[1:6, :])      # rows of degree ≤ 2: exact in both
```

The rows of degree ≤ 2 are exact in both, because the images of those
monomials stay within degree 4. The higher rows differ: the Taylor matrix drops
the terms beyond degree 4, while the fit spreads them over the basis.

Because the map fixes the origin, the image of a monomial contains no monomial
of lower degree, so the blocks below the diagonal of ``K`` vanish.
`edmd_matrix` enforces this by default, fitting each degree block of rows to
the monomials of equal or higher degree only. The snapshots must then be
measured from the fixed point. `triangular = false` fits every entry:

```@example track
below = [b.degree[i] > b.degree[j] for i in 1:b.N, j in 1:b.N]
maximum(abs, Ke[below]), maximum(abs, edmd_matrix(b, X, Y; triangular = false)[below])
```

## Fitted invariants: `fit_invariant`

[`fit_invariant`](@ref) fits a polynomial invariant by least squares on a sample
of points: among polynomials of unit variance over the sample, the one whose
change along the map, ``\sum_x [g(M(x)) - g(x)]^2``, is smallest. Like EDMD it
needs one application of the map per point and no expansion. Unlike the
square-matrix invariants it has no small parameter, so it is good uniformly
over the sample rather than exact at the fixed point. The sample should avoid
the region where particles are lost; here a 5-turn survival test thins a grid
of the box ``\pm 0.6``:

```@example track
sample = [[x, p] for x in -0.6:0.025:0.6 for p in -0.6:0.025:0.6 if survives(f, [x, p], 5; bound = 0.7)]
g = fit_invariant(f, MonomialBasis(2, 12), sample)
ka = koopman_analysis(TaylorMap(f, 2, 9))
for a in (0.1, 0.3, 0.45)
    o = orbit(f, [a, 0.0], 3000)
    println("x0 = ", a, ":  fitted ", round(invariant_fluctuation(g, o); sigdigits = 2),
            ",  Koopman |w|²/2 of order 9 ", round(invariant_fluctuation(invariant(ka, 1), o); sigdigits = 2))
end
```

Near the fixed point the Koopman action is far better. From ``x_0 = 0.3``
out to the dynamic aperture (0.48 along ``x``) the fit follows the orbits to
1 to ``3\times10^{-5}``, where the Koopman action is off by ``2\times10^{-4}`` to
``10^{-2}``.

The second form, `fit_invariant(f, start, points; degree, keep)`, keeps the
terms of degree up to `keep` of a polynomial `start` and fits the terms of
degree `keep + 1` to `degree`. With `keep = 2` and an eigenvalue-1 invariant
from [`approximate_invariant`](@ref), the leading term is the linear action;
with a larger `keep` the fit corrects only the high-degree terms of the
square-matrix invariant, which are those that fail at large amplitude.

```@example track
I3 = approximate_invariant(koopman_analysis(TaylorMap(f, 2, 3)), 1)
h = fit_invariant(f, I3, sample; degree = 12)
invariant_fluctuation(I3, orbit(f, [0.3, 0.0], 3000)), invariant_fluctuation(h, orbit(f, [0.3, 0.0], 3000))
```

Both forms take `turns` (the change over several turns, for a slow phase),
`weight(x)` (for example the relative rather than the absolute change) and
`mask(e)` (only the monomials a symmetry allows).
