# Conventions and limitations

## Conventions

**Phase space.** Coordinates are ordered ``(x_1, p_1, x_2, p_2, \dots)``, in
canonical pairs. Maps are expanded about a fixed point placed at the origin:
`TaylorMap(f, nv, order; center)` moves it there, and the lattice constructor
uses the closed orbit. Phase-space points passed to an analysis are deviations
from the fixed point.

**Normal coordinates.** For each degree of freedom,
``z_j = \hat x_j - i\hat p_j`` in Courant–Snyder normalised coordinates (for an
uncoupled plane), so that ``|z_j|^2 = 2J_j`` with ``J_j`` the linear action, and
the linear map multiplies ``z_j`` by ``\lambda_j = e^{2\pi i\nu_j}``. The complex
normal coordinates of the whole map are
``u = (z_1, \bar z_1, z_2, \bar z_2, \dots) = V^{-1}x``
(see [`LinearNormalization`](@ref)).

**Tunes** are fractional and signed, in ``(-1/2, 1/2]``: a tune of 0.7 is
reported as ``-0.3``. NAFF on a real signal returns ``|\nu|``.

**Koopman matrix.** ``K_{ij}`` is the coefficient of monomial ``j`` in the image
of monomial ``i``: ``(\psi_i \circ M)(z) = \sum_j K_{ij}\psi_j(z)``. An observable
with coefficient row ``c`` maps to ``cK``, and eigenfunctions are *left*
eigenvectors. In complex normal coordinates ``K`` is upper triangular.

**Monomial order.** Monomials are in the graded order of PolySeries: index 1 is
the constant, indices ``2, \dots, n_v + 1`` the variables, then degree 2, and so
on. Coefficient vectors are therefore interchangeable with PolySeries `CTPS`
polynomials of the same number of variables and order.

**Results are plain data.** Analyses return structs with documented fields
and polynomial functions; every diagnostic accepts any callable observable.

## Validation

`Pkg.test()` checks the package against tracking and published values,
including:

- Hénon map (2-D and 4-D): Koopman and normal-form tunes against NAFF, to
  ``10^{-9}`` at small amplitude;
- McMillan map, 2-D and 4-D: invariant-flow tunes against tracking and against
  Eq. (27) of [arXiv:2512.16060](https://arxiv.org/abs/2512.16060), reproduced
  to ``10^{-10}``. Its polynomial invariant is recovered exactly by
  [`fit_invariant`](@ref), and the torus from [`invariant_torus`](@ref) has
  Danilov's tune to ``10^{-12}``; with hyperbolic linear maps added in other
  planes, [`transverse_growth`](@ref) gives their exponents
  (``\log\frac{3 + \sqrt 5}{2}``, and ``\log(2 + \sqrt 3)`` in a third plane) to
  ``10^{-8}``, and 0 for a rotation;
- the relations between the methods on [The method](@ref) page: the Jordan
  chain against the Koopman phase advance, the absence of a Jordan block at
  eigenvalue 1, and the order-by-order accuracy of the two invariants;
- a FODO ring with sextupoles through TrackPad: linear tunes, chromatic tune
  change, amplitude-dependent tunes against tracked NAFF (``10^{-8}``) and
  detuning coefficients against TrackPad's own (2 %).

## Scope and limitations

- The analysis is **perturbative** about a linearly stable fixed point.
  Accuracy falls off toward the dynamic aperture and near resonances; watch
  `min_denominator` on each mode and [`invariant_fluctuation`](@ref) along a
  tracked orbit.
- **Unstable fixed points** and integer or half-integer linear tunes are
  rejected by [`linear_normalization`](@ref).
- **Resonances.** With `resonances = …` the near-resonant terms are kept in the
  invariant subspace and in the normal form, but the resonant invariants
  (island positions and widths) are not yet derived from them.
- **Lattice maps** are 4-D transverse at fixed momentum. Synchrotron motion
  (6-D) and maps with parameters are not handled yet.
- **Size.** The Koopman matrix is dense, ``N \times N`` with
  ``N = \binom{n_v + n}{n_v}`` for ``n_v`` variables at order ``n``: 4-D order 9
  has ``N = 715``, 4-D order 13 has ``N = 2380``.
- [`naff`](@ref) costs ``O(T^2)`` for ``T`` turns.

Planned: resonant normal forms and island analysis, parameter-dependent and
6-D maps, alternative Koopman bases and data-driven eigenfunctions, and
iterative refinement of the eigenfunctions beyond the Taylor radius.
