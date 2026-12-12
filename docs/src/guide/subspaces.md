# Subspaces, Jordan chains and invariants

The eigenfunction of [`koopman_analysis`](@ref) comes from one invariant
subspace of the Koopman matrix. The same matrix has a subspace for every
eigenvalue ``\lambda^{\mathbf n} = \prod_j \lambda_j^{n_j}``, and two of them are
classical methods. See [One matrix, several methods](@ref) for the theory.

```@example sub
using Konda
f = henon_map(0.215)
ka = koopman_analysis(TaylorMap(f, 2, 9))
x0 = [0.2, 0.0]
nothing # hide
```

## Any eigenvalue: `koopman_subspace`

`koopman_subspace(ka, n)` takes one integer per degree of freedom (or a single
index `j`, meaning ``\mathbf n = \mathbf e_j``) and returns a
[`KoopmanSubspace`](@ref). Its `functions` are polynomials of the phase-space
point that the map transforms linearly among themselves:
``\mathbf F \circ M = B\,\mathbf F`` up to the truncation order.

```@example sub
s = koopman_subspace(ka, [2])             # eigenvalue λ², the second harmonic
```

```@example sub
F = s.functions
maximum(abs, [Fi(f(x0)) for Fi in F] - s.B * [Fi(x0) for Fi in F])   # the linear law at x0
```

``\mathbf n = \mathbf e_j`` is the subspace of `ka.modes[j]`, ``\mathbf n = 0`` the
invariants, and a combination such as ``(1, -2)`` the functions that evolve
with ``\nu_1 - 2\nu_2``.

## The square-matrix method: `jordan_form`

`jordan_form(ka, j)` brings the subspace of ``e^{i\mu_j}`` to Jordan form, as in
L. H. Yu's square-matrix method: ``UK = e^{i\mu I + \tau}U``. The first chain is
the longest and starts from the function whose linear part is ``z_j``; its
first two functions are the ``w_0`` and ``w_1`` of the method, and
``-iw_1/w_0`` is the phase advance.

```@example sub
jf = jordan_form(ka, 1)
w0, w1 = jf.functions[1], jf.functions[2]
-im * w1(x0) / w0(x0), phase_advance(ka, 1, x0)
```

With two degrees of freedom the subspace splits into several blocks:

```@example sub
ka4 = koopman_analysis(TaylorMap(henon_map_4d(0.21, 0.31), 4, 7))
jordan_form(ka4, 1).blocks
```

`jordan_form(ka, s)` decomposes any subspace `s` whose eigenvalues are all
equal. An analysis with `resonances` mixes nearby eigenvalues and has no single
Jordan form, so it is rejected.

## Polynomial invariants: eigenvalue 1

`approximate_invariants(ka)` returns the real polynomials ``f`` with
``f \circ M = f`` up to the truncation order, one for each monomial
``\prod_j |z_j|^{2a_j}``, together with the exponents ``a`` and the defect
``\max|B - I|``:

```@example sub
inv = approximate_invariants(ka)
inv.exponents, inv.defect
```

The defect is at rounding level: the eigenvalue-1 subspace has no Jordan block
(away from resonances). `approximate_invariant(ka, j)` picks the one led by the
linear action ``J_j``:

```@example sub
I1 = approximate_invariant(ka, 1)
orb = orbit(f, x0, 4096)
invariant_fluctuation(I1, orb), invariant_fluctuation(invariant(ka, 1), orb)
```

From the same map this invariant is one order less accurate than
``|w_j|^2/2`` (the second number): it starts at degree 2 where ``w_j`` starts at
degree 1. The invariant of order ``n + 1`` matches ``|w_j|^2/2`` of order ``n``:

```@example sub
I1_10 = approximate_invariant(koopman_analysis(TaylorMap(f, 2, 10)), 1)
invariant_fluctuation(I1_10, orb)
```

### Choosing among the invariants: `select`

The invariant led by ``J_j`` is not unique. Adding any combination of the other
functions of the subspace with leading degree 4 or more keeps the quadratic
part and the invariance up to the truncation order:

```math
g = \tfrac12 F_{\mathbf e_j} + \sum_{|\mathbf a| \ge 2} \beta_{\mathbf a} F_{\mathbf a},
\qquad F_{\mathbf a} = \prod_k |z_k|^{2a_k} + \dots
```

The keyword `select` of `approximate_invariant` chooses the
``\beta_{\mathbf a}``:

- `:normal` (default): ``\beta = 0``, so in normal coordinates ``g`` has no
  other ``\prod_k |z_k|^{2a_k}`` term.
- `:minnorm`: the minimum-norm solution of the recursive construction of Li,
  Xu and Hao (arXiv:2501.07568). At each even degree, the phase-space
  coefficients of ``g`` are orthogonal to those of the products of the linear
  actions of that degree.
- `:residual`: their residual averaging. Degree by degree, the
  ``\beta_{\mathbf a}`` minimise ``\int_{\text{box}} |\nabla r|^2``, with ``r`` the
  leading one-turn residual of ``g`` truncated at that degree.
- `:fit`: all ``\beta_{\mathbf a}`` are fitted together, by least squares on the
  one-turn change over a sample of points (map `M`, `points`, and optionally
  `turns` and `weight`, as in [`fit_invariant`](@ref)).

On the Hénon map the default is the best of the first three:

```@example sub
sample = [[x, p] for x in -0.4:0.02:0.4 for p in -0.4:0.02:0.4 if survives(f, [x, p], 50; bound = 1.0)]
orb35 = orbit(f, [0.35, 0.0], 4096)
[s => invariant_fluctuation(approximate_invariant(ka, 1; select = s, M = f, points = sample), orb35)
 for s in (:normal, :minnorm, :residual, :fit)]
```

At the three amplitudes 0.1, 0.2 and 0.35, `:minnorm` fluctuates 4 to 5 times more
than `:normal`, and `:residual` 2.6 to 3.7 times more. The fit is 1.4 to 2.3 times better.
The choice matters more for the integrable McMillan map. Its
invariant ``K`` is a polynomial of degree 4, and the order-7 subspace contains it.
Residual averaging finds it, and so does the fit, while the default does not:

```@example sub
fm, K = mcmillan_map(1.6, 1.0), mcmillan_invariant(1.6, 1.0)
km = koopman_analysis(TaylorMap(fm, 2, 7))
orbm = orbit(fm, [0.5, 0.0], 1024)
[s => invariant_fluctuation(approximate_invariant(km, 1; select = s), orbm)
 for s in (:normal, :minnorm, :residual)]
```

For a symmetric box only its shape matters (the residual is homogeneous), so
`box` (default 1) needs setting only when the coordinates have different
scales. `:residual` uses the first residual degree that depends on the
``\beta_{\mathbf a}``: ``2k + 2`` instead of ``2k + 1`` for maps odd in ``x``,
such as this one.
