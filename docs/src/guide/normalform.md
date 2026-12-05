# Normal forms and resonances

## The normal form

[`normal_form`](@ref) computes the classical order-by-order normal form of a
real Taylor map: a transformation ``u = A(\zeta)`` from nonlinear normal
coordinates ``\zeta`` to the linear ones, and a normal-form map ``N`` that keeps
only resonant terms. Without resonances ``N`` is an amplitude-dependent
rotation, ``\zeta_j \mapsto e^{2\pi i\nu_j(|\zeta|^2)}\zeta_j``.

```@example nf
using Konda
f = henon_map(0.215)
m = TaylorMap(f, 2, 9)
nf = normal_form(m)
```

It takes the same `order`, `resonances`, `tol` and `normalization` keywords as
[`koopman_analysis`](@ref), and offers the same per-point quantities:

```@example nf
x = [0.2, 0.0]
normal_coordinates(nf, x), actions(nf, x), tunes(nf, x)
```

The normal form also gives the first-order detuning coefficients
``\partial\nu_j/\partial J_k``, in the units of the phase-space coordinates:

```@example nf
detuning(nf)
```

The normal form and the Koopman eigenfunction solve the same equations in
different ways (see [Normal forms](@ref theory-normal-forms)), so their tunes agree to the
truncation order:

```@example nf
ka = koopman_analysis(m)
orb = orbit(f, x, 4096)
tunes(nf, orb[1:64, :]), tunes(ka, orb[1:64, :]), tune_naff(orb)
```

The fields `A`, `Ainv` and `N` are complex [`TaylorMap`](@ref)s in the
coordinates ``(z_1, \bar z_1, \dots)``, ready for further manipulation.

## Finding the relevant resonances

[`resonance_table`](@ref) lists the resonances ``\mathbf n\cdot\boldsymbol\nu = k``
closest to a working point, up to a given order. It accepts a tune vector, a
[`LinearNormalization`](@ref), a [`KoopmanAnalysis`](@ref) or a
[`NormalForm`](@ref):

```@example nf
resonance_table([0.21, 0.31]; max_order = 4, nmax = 5)
```

[`working_point_diagram`](@ref) draws the same distances over the whole tune
plane, to compare the working point with its neighbourhood: see
[Choosing a working point](@ref).

Being close to a resonance matters only if the map drives it.
[`driving_terms`](@ref) ranks the terms of the eigenfunction by their size at a
given amplitude, and reports the resonance each one drives and its distance
from it (the denominator):

```@example nf
driving_terms(ka, 1; amplitude = 0.3, nmax = 4)
```

A large term with a small denominator is the resonance that distorts the
invariant tori first. Each mode also records the smallest denominator met in
its construction, `ka.modes[j].min_denominator`.

## Keeping a resonance

Near a resonance the non-resonant eigenfunction divides by a small number. At
``\nu = 0.332``, close to ``3\nu = 1``:

```@example nf
g = henon_map(0.332)
mg = TaylorMap(g, 2, 7)
koopman_analysis(mg).modes[1]
```

The `resonances` keyword keeps the terms on the listed resonances in the
subspace (or in ``N``) instead of dividing by their denominators:

```@example nf
kr = koopman_analysis(mg; resonances = [[3]])
kr.modes[1]
```

The functions of the resonant subspace still obey the linear law
``\mathbf w \circ M = B\mathbf w``, now with several nearby eigenvalues on the
diagonal of ``B``, and this law describes the resonant motion. ``|w_j|`` alone,
however, is no longer an invariant. The resonant invariants themselves
(island positions and widths) are not yet derived from this structure; see
[Conventions and limitations](@ref).
