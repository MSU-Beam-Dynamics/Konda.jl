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
