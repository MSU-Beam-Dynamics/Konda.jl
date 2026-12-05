# Tracking, NAFF and EDMD

Konda includes the reference tools needed to check an analysis against the
map itself: tracking, survival and dynamic aperture, frequency analysis, an
invariance measure, and a Koopman matrix fitted to tracking data.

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

NAFF costs ``O(T^2)`` in the number of turns ``T``, and with the Hann window
its accuracy improves quickly with ``T``. On a regular orbit like this one,
NAFF on 64 turns and the Koopman tune averaged over the same 64 turns are both
accurate to about ``10^{-8}``; the Koopman tune from the starting point alone
needs no tracking at all:

```@example track
ν = tune_naff(orb)
x0 = orb[1, :]
tune_naff(orb[1:65, :]) - ν, tune(ka, 1, orb[1:64, :]) - ν, tune(ka, 1, x0) - ν
```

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
