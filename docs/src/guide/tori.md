# Invariant tori

The Koopman eigenfunctions and the polynomial invariants describe all the tori
near the fixed point at once, with an accuracy that falls off with amplitude. A
single torus can be computed much more accurately, to rounding, by solving its
invariance equation directly:

```math
M^q\big(z(\boldsymbol\theta)\big) = z(\boldsymbol\theta + 2\pi\boldsymbol\nu),
\qquad
z(\boldsymbol\theta) = \sum_{\mathbf m} \mathbf a_{\mathbf m} \cos(\mathbf m\cdot\boldsymbol\theta) + \mathbf b_{\mathbf m} \sin(\mathbf m\cdot\boldsymbol\theta).
```

[`InvariantTorus`](@ref) holds such a Fourier series in ``d`` angles together
with its rotation vector ``\boldsymbol\nu``. [`invariant_torus`](@ref) solves
for the coefficients and ``\boldsymbol\nu`` by Gauss–Newton, from a first guess.
Each step needs ``M^q`` and its tangent map at a set of collocation angles,
and no tracking. The method is described on [The method](@ref theory-tori) page.

## The torus through a point

Newton converges from a guess close to the torus, and the Koopman
eigenfunctions supply one. In the variables ``\mathbf w`` a torus is close to
``\mathbf w(\boldsymbol\theta) = \mathbf w(z_0)\, e^{i\boldsymbol\theta}``,
and [`from_eigenfunctions`](@ref) takes it back to phase space:

```@example tori
using Konda
f = henon_map_4d(0.282, 0.6135)
W = eigenfunction_map(koopman_analysis(TaylorMap(f, 4, 5)))
z0 = [0.15, 0.0, 0.15, 0.0]
w0 = W(z0)
guess = InvariantTorus(θ -> from_eigenfunctions(W, w0 .* cis.(θ); guess = z0).point, W.tunes, 10)
torus_error(f, guess)
```

The constructor fits the Fourier coefficients to the function of the angles by
least squares; `10` asks for the harmonics ``|m_1|, |m_2| \le 10``.
[`torus_error`](@ref) is the largest ``|M(z(\boldsymbol\theta)) - z(\boldsymbol\theta + 2\pi\boldsymbol\nu)|``
over quasi-random angles. The order-5 eigenfunctions leave an error of a few
``10^{-3}`` at this amplitude. Solving the invariance equation removes it:

```@example tori
s = invariant_torus(f, guess; anchor = z0)
s.converged, s.residual, torus_error(f, s.torus)
```

`anchor = z0` asks for the torus through ``z_0``: ``z(0) = z_0`` fixes both its
phases and which torus of the family it is. What remains is the truncation of
the series. The tunes agree with NAFF on 16384 tracked turns, and
[`torus_deviation`](@ref) compares the torus with tracking from its own point
``z(0)``: the distance between ``M^n(z(0))`` and ``z(2\pi n\boldsymbol\nu)``.

```@example tori
o = orbit(f, z0, 16384)
s.torus.tunes .- [tune_naff(o, 1), tune_naff(o, 2)]
```

```@example tori
torus_deviation(f, s.torus, [10, 100, 1000])
```

The deviation starts at the invariance error and then grows with the number of
turns, from the error of the tunes. More harmonics reduce both. `InvariantTorus(t, H)` copies a torus onto another set of
harmonics, as the next first guess:

```@example tori
s12 = invariant_torus(f, InvariantTorus(s.torus, 12); anchor = z0)
torus_error(f, s12.torus), s12.torus.tunes .- [tune_naff(o, 1), tune_naff(o, 2)]
```

## Collocation angles and first guesses

By default the equations are imposed at quasi-random angles, twice as many
equations as unknowns, and solved by least squares. With exactly as many
equations as unknowns (for example the grid of ``2K + 1`` angles per angle for
the harmonics ``|m_i| \le K``, where the series is a trigonometric
interpolant) the discrete equations also have spurious solutions: they hold
on the grid and fail between its points. Pass `angles` to choose the
collocation points.

Gauss–Newton needs a guess within the basin of the torus. From a poor one it
stops at a stationary point of the least-squares problem, which is not a
torus; `converged` only reports that the iteration stopped there. A circle at
the linear tune is a poor guess for the McMillan map, whose curves are
elongated:

```@example tori
M = mcmillan_map(1.6, 1.0)
circle = InvariantTorus(θ -> [0.5cos(θ), -0.5sin(θ)], [acos(0.8) / 2π], 24)
bad = invariant_torus(M, circle)
bad.converged, bad.residual, torus_error(M, bad.torus)
```

The residual and the invariance error show it. Other first guesses:

- **A tracked orbit.** `InvariantTorus(orbit, tunes, H)` fits the rows of an
  orbit at the angles ``2\pi n\boldsymbol\nu``, with the tunes from NAFF. It
  works where the eigenfunctions do not converge, for example far from the
  fixed point or on a resonance.
- **Points at given angles.** `InvariantTorus(angles, points, tunes, H)`, for
  example points swept by the Hamiltonian flows of approximate invariants,
  ``z(\boldsymbol\theta) = \Phi(T\boldsymbol\theta/2\pi)\, z_0`` with the loop
  times ``T`` of [`invariant_flow_tunes`](@ref).
- **A neighbouring torus**, along a family: the previous solution, possibly
  scaled, as in the continuation below.

A symmetry of the map is imposed with `mask(c, m)`, which keeps the
coefficients of harmonic ``\mathbf m`` in coordinate ``c`` that the symmetry
allows; the others stay zero. For a map that commutes with ``z \mapsto -z``,
`mask = (c, m) -> isodd(sum(m))`.

## Lower-dimensional tori at a resonance

On a resonance ``m_1\nu_x + m_2\nu_y = n`` the two-dimensional tori with those
tunes break up into islands. What remains of them is a family of
one-dimensional tori, closed curves on which the resonant angle is fixed:
elliptic at the island centres, hyperbolic between them. They are tori with
fewer angles than degrees of freedom, so ``z(0) = z_0`` would over-determine
them. Instead `anchor` lists conditions on single coordinates at
``\boldsymbol\theta = 0``, one for the phase and one for the member of the
family.

The 4-D Hénon map at tunes ``(0.18, 0.405)`` lies 0.01 below the coupling
resonance ``\nu_x + 2\nu_y = 1``. An orbit locked to the resonance gives the
first guess, with ``\omega = \nu_y`` from NAFF; the phase is shifted so that
``p_y(0) = 0`` with ``y(0) > 0``:

```@example tori
MB = henon_map_4d(0.18, 0.405)
zB = [-0.010, 0.0, 0.0444, 0.0]
ω = mod(tune_naff(orbit(MB, zB, 8192), 2), 1)
t0 = InvariantTorus(orbit(MB, zB, 40000), [ω], 32)
φ = range(0, 2π; length = 4001)
k = findfirst(i -> t0(φ[i])[4] * t0(φ[i+1])[4] <= 0 && t0(φ[i])[3] > 0, 1:4000)
t = InvariantTorus(θ -> t0(θ + φ[k]), [ω], 32)
torus_error(MB, t)
```

The family is then followed in ``y(0)``, each torus from the previous one, with
the anchor ``p_y(0) = 0``, ``y(0) = y_0``. [`transverse_growth`](@ref) tells
elliptic from hyperbolic: it follows the tangent map along the torus on the
directions transverse to the torus and to its family, and returns, after the
given numbers of turns, the growth factor of each transverse degree of freedom
(here one: the map has two degrees of freedom and the torus one angle) and the
corresponding rates. A torus with ``d`` angles in a map of ``N`` degrees of
freedom has ``N - d`` of them, each elliptic or hyperbolic with its own rate; a
1-D torus of a 6-D map has two.

```@example tori
for y0 in 0.050:0.004:0.062
    global t
    t = invariant_torus(MB, t; anchor = [4 => 0.0, 3 => y0]).torus
    P = transverse_growth(MB, t, [1000, 3000]).growth[:, 1]
    println("y(0) = ", y0, ":  ω = ", round(t.tunes[1]; digits = 8), ",  error ",
            round(torus_error(MB, t); sigdigits = 2), ",  growth after 10³, 3·10³ turns ", round.(P; sigdigits = 2))
end
```

Up to ``y(0) = 0.058`` the growth factor stays of order 1: the tori are elliptic.
At 0.062 it rises by 14 orders of magnitude in 2000 turns, a transverse
Lyapunov exponent of about 0.016 per turn: the family has turned hyperbolic.
`fix_tunes = true` instead holds ``\boldsymbol\nu`` at the guess's value and
replaces the anchor on ``y(0)``, which picks the member of the family by its
tune; at a given ``\omega`` the elliptic and the hyperbolic torus both exist,
and the first guess decides which one Newton finds.
