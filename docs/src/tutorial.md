# Tutorial: the Hénon map

This tutorial takes one map from start to finish. It builds the Koopman
analysis step by step, explains every object that Konda prints along the way,
and checks each result against tracking. It assumes you know what a one-turn
map, a tune and an action are, but not what a Koopman operator is. The
derivations are on [The method](@ref); this page is about what the numbers
mean and how to tell whether they can be trusted.

All code on this page runs when the documentation is built, so the outputs are
those of the current version of Konda. The script
[`examples/henon.jl`](https://github.com/MSU-Beam-Dynamics/Konda.jl/blob/main/examples/henon.jl)
runs the same steps and prints more comparisons.

```@setup tutorial
using CairoMakie
CairoMakie.activate!(type = "png", px_per_unit = 1.5)
```

## The idea in brief

A one-turn map ``M`` moves particles. Its *Koopman operator* moves functions of
phase space instead, ``(Uf)(z) = f(M(z))``, and it is linear even when ``M`` is
not. The function to look for is the complex action-angle variable

```math
w = \sqrt{2J}\, e^{i\theta}, \qquad w \circ M = e^{2\pi i\,\nu(J)}\, w ,
```

which the map multiplies by a phase that depends on the action ``J``. If ``w``
is known as a function of ``(x, p)``, then at any phase-space point
``|w|^2/2`` is the action and the rotation of ``w`` gives the tune, without
tracking. Konda finds ``w`` as a polynomial, by linear algebra on the matrix
of the Koopman operator acting on monomials. The steps are:

1. expand the map into a Taylor map;
2. find the linear normal coordinates;
3. build the Koopman matrix and extract the eigenfunction ``w``;
4. read the tune and the action from ``w``, and compare them with tracking;
5. see how the accuracy depends on the amplitude and on the truncation order,
   and where the method stops working.

The notation used throughout:

| Symbol | Meaning |
|:---|:---|
| ``x, p`` | the phase-space coordinates of the one degree of freedom |
| ``\nu`` | the linear tune, here ``0.215`` |
| ``z = \hat x - i\hat p`` | the complex linear normal coordinate, from normalised ``\hat x, \hat p``; for the Hénon map ``z = x - ip`` |
| ``J = \lvert z\rvert^2/2`` | the linear action |
| ``\lambda = e^{i\mu}`` | the factor by which the linear map multiplies ``z``; ``\mu = 2\pi\nu`` is the linear phase advance |
| ``w`` | the Koopman eigenfunction, ``z`` plus terms of higher degree |
| ``\varphi`` | the phase advance of ``w`` per turn in excess of ``2\pi\nu``; the tune is ``\nu + \operatorname{Re}\varphi/2\pi`` |

## The map

The Hénon map is a thin sextupole kick followed by a linear rotation by the
phase advance ``2\pi\nu``:

```math
\begin{pmatrix} x \\ p \end{pmatrix} \mapsto
R(2\pi\nu) \begin{pmatrix} x \\ p - x^2 \end{pmatrix}, \qquad
R(\mu) = \begin{pmatrix} \cos\mu & \sin\mu \\ -\sin\mu & \cos\mu \end{pmatrix}.
```

It preserves area, its fixed point is the origin, and its linear tune is
``\nu``. In Konda it is a plain Julia function of a vector, `henon_map(ν)`.
[`TaylorMap`](@ref)`(f, nv, order)` expands such a function about the origin:
`nv` is the number of phase-space variables (2 for one degree of freedom,
ordered ``(x, p)``) and `order` is the highest total degree kept. The expansion
evaluates `f` on truncated power series, so the coefficients are exact
derivatives, not finite differences.

```@example tutorial
using Konda, LinearAlgebra, Printf

ν = 0.215
f = henon_map(ν)
m = TaylorMap(f, 2, 9)            # 2 variables, terms up to degree 9
```

The Taylor map is called like the function it approximates. The Hénon map is
itself a polynomial of degree 2, so here the Taylor map is exact and the
difference is rounding. For a lattice the difference would show the
truncation error of the map.

```@example tutorial
x0 = [0.2, 0.0]
m(x0) - f(x0)
```

The truncation order still matters for an exact polynomial map: it fixes the
space of polynomials in which the analysis works, as the next sections show.
The linear part of the map is the one-turn matrix ``R(2\pi\nu)``, and half its
trace is ``\cos 2\pi\nu``:

```@example tutorial
linear_part(m)
```

```@example tutorial
acos(tr(linear_part(m)) / 2) / 2π
```

[`orbit`](@ref)`(f, x, n)` tracks a particle for `n` turns. It returns an
``(n + 1) \times 2`` matrix: row ``k`` is the point after ``k - 1`` turns, and
the columns are ``x`` and ``p``. Tracked orbits show what the analysis has to
describe:

```@example tutorial
amplitudes = 0.05:0.05:0.45
orbits = [orbit(f, [a, 0.0], 1000) for a in amplitudes]   # rows are turns
islands = [orbit(f, [a, 0.0], 1000) for a in (0.48, 0.55)]
fig = Figure(size = (520, 480))
ax = Axis(fig[1, 1]; xlabel = "x", ylabel = "p", aspect = DataAspect(),
          title = "Hénon map, ν = 0.215: 1000 turns per orbit")
for orb in [orbits; islands]
    scatter!(ax, orb[:, 1], orb[:, 2]; markersize = 2, color = :black)
end
fig
```

Near the origin each orbit traces a closed curve, an invariant curve of the
map (a one-dimensional torus). Linear motion would give circles; the sextupole
deforms the curves more and more as the amplitude grows. The tune changes with
amplitude too. It decreases from 0.215, and where it reaches ``1/5`` the curves
give way to the chain of five islands of the ``5\nu = 1`` resonance, which the
two outer starting points, beyond ``x \approx 0.47``, show. The analysis on
this page describes the region inside the island chain.

## Linear normal coordinates

Everything starts from the linear part. [`linear_normalization`](@ref) finds
the complex coordinate ``z`` that the linear map simply multiplies by
``\lambda = e^{2\pi i\nu}``:

```@example tutorial
nrm = linear_normalization(m)
```

```@example tutorial
nrm.V
```

The matrix `V` expresses ``(x, p)`` in terms of ``(z, \bar z)``:
``x = (z + \bar z)/2`` and ``p = i(z - \bar z)/2``, that is, ``z = x - ip``. The
linear part of the Hénon map is a pure rotation, so no rescaling is needed. For
a lattice, `V` contains the Twiss parameters (and the coupling), and ``z`` is
the normalised ``\hat x - i\hat p``. [`to_normal`](@ref) gives ``z`` at a point,
one value per degree of freedom. One turn of the linear map rotates it by
``2\pi\nu``:

```@example tutorial
z0 = only(to_normal(nrm, x0))
z0, angle(only(to_normal(nrm, linear_part(m) * x0)) / z0) / 2π
```

At ``x_0`` the linear action is ``J = |z|^2/2 = 0.02``. Tunes in Konda are
fractional and signed, in ``(-1/2, 1/2]``, with this sense of rotation (see
[Conventions and limitations](@ref)).

## The Koopman matrix

[`koopman_analysis`](@ref) does the rest of the construction in one call. It
rewrites the map in the coordinates ``(z, \bar z)``, builds its Koopman matrix
on the monomials, and extracts the eigenfunction of each degree of freedom.

```@example tutorial
ka = koopman_analysis(m)
```

The result holds the analysed map (`ka.map`), the linear normalisation found
above (`ka.normalization`), the Koopman matrix (`ka.K`) and one mode per degree
of freedom (`ka.modes`). The matrix acts on the monomials ``z^a \bar z^b`` with
``a + b \le 9``. There are ``\binom{11}{2} = 55`` of them, in graded order: the
constant, the two of degree 1, the three of degree 2, and so on.
[`exponents`](@ref) gives ``(a, b)`` for each index:

```@example tutorial
b = ka.map.basis
[exponents(b, i) for i in 1:6]
```

Row ``i`` of the matrix is the image of monomial ``i`` after one turn: `K[i, j]`
is the coefficient of monomial ``j`` in that image, and terms above degree 9 are
dropped. A function with coefficient row ``c`` becomes ``cK`` after one turn,
so eigenfunctions are *left* eigenvectors of ``K``. In normal coordinates the
matrix is upper triangular, and its diagonal holds the factor
``\lambda^{a - b}`` by which each monomial rotates at linear order:

```@example tutorial
istriu(ka.K)
```

```@example tutorial
[(exponents(b, i), round(ka.K[i, i]; digits = 3)) for i in 1:6]
```

``z`` rotates with ``\lambda = 0.218 + 0.976i``, ``z^2`` with ``\lambda^2``, and
``z\bar z = |z|^2`` does not rotate at all (factor 1): at linear order it is an
invariant.

## The Koopman mode

Several monomials share the factor ``\lambda`` of ``z``: every
``z|z|^{2k} = z^{k+1}\bar z^k`` does. The eigenvalue ``\lambda`` is therefore
degenerate, and Konda works with the whole subspace that these monomials span.
`ka.modes[1]`, a [`KoopmanMode`](@ref), describes it for the first, and here
only, degree of freedom:

```@example tutorial
mode = ka.modes[1]
```

**`plane 1`** is the degree of freedom, and **`tune 0.215`** its linear tune
``\nu``.

**`subspace dimension 5`** counts the monomials with the factor ``\lambda``. Up
to degree 9 they are ``z, z|z|^2, z|z|^4, z|z|^6, z|z|^8``:

```@example tutorial
[exponents(b, i) for i in mode.indices]
```

**`min denominator 0.406`** is the smallest divisor met in the construction.
Each coefficient of ``w`` outside this subspace is found by dividing by
``\lambda^{a-b} - \lambda``. Its modulus is ``2\sin(\pi\Delta)``, where
``\Delta = |n\nu - k|`` is the distance of the tune from a resonance
``n\nu = k``. An analysis of order ``N`` meets the resonances of order up to
``N + 1`` that the map drives. Here the closest of them is ``9\nu = 2``, at
``\Delta = 0.065``:

```@example tutorial
2sin(π * abs(9ν - 2))
```

A value of order one, as here, is healthy. A value much smaller than one means
that a nearby resonance inflates some coefficients of ``w``;
[Normal forms and resonances](@ref) shows how to keep such a resonance in the
analysis instead. [Choosing a working point](@ref) shows the same distances
over the whole tune plane.

On this subspace the map acts linearly. The rows of `mode.W` are five
polynomials ``\mathbf w = (w_1, \dots, w_5)``, starting with ``z``,
``z|z|^2``, … respectively, and one turn transforms them among themselves by
the ``5 \times 5`` matrix ``B``:

```math
\mathbf w \circ M = B\, \mathbf w .
```

```@example tutorial
round.(mode.B; digits = 3)
```

``B`` is upper triangular with ``\lambda`` along its whole diagonal. If it were
diagonal, ``w_1`` would be an exact eigenfunction with the fixed eigenvalue
``\lambda``, and the tune would not depend on the amplitude. The entries above
the diagonal carry the amplitude dependence: the first row says
``w_1 \circ M = \lambda w_1 + B_{12} w_2 + \dots``, and since
``w_2 \approx z|z|^2 = 2J\, w_1``, the extra phase of ``w_1`` grows with ``J``.
Konda writes ``B = \lambda \exp(L)``. The matrix `mode.L` is strictly upper
triangular, and its entry ``L_{12}`` gives the tune shift to lowest order,
``\nu(J) \approx \nu + (\operatorname{Im} L_{12}/\pi)\, J``:

```@example tutorial
imag(mode.L[1, 2]) / π              # ∂ν/∂J at J = 0
```

The classical normal form gives the same detuning coefficient (see below).

[`koopman_residual`](@ref) checks that ``WK = BW`` was solved correctly. It
returns the largest entry of ``WK - BW`` relative to the largest entry of
``BW``, which should be at rounding level:

```@example tutorial
koopman_residual(ka, 1)
```

This checks the linear algebra, not the physics: it cannot see that the map was
truncated at degree 9. How well the result describes the real motion is
measured against tracking in the sections below.

## The eigenfunction

The eigenfunction ``w`` is the first of these functions, the one that starts
with ``z``. [`eigenfunction`](@ref) returns it as a polynomial of the original
coordinates ``(x, p)``, a [`PolyFunction`](@ref) that is called like a
function:

```@example tutorial
w = eigenfunction(ka, 1)
```

Its first terms in the normal coordinates are in row `mode.pivot` of `mode.W`,
which holds ``w`` on the monomials of ``(z, \bar z)``:

```@example tutorial
wz = mode.W[mode.pivot, :]
[(exponents(b, i), round(wz[i]; digits = 3)) for i in 2:6]
```

So ``w = z + (-0.156 + 0.125i)\, z^2 + (0.312 + 0.25i)\, z\bar z
+ (-0.061 + 0.125i)\, \bar z^2 + \dots``. The quadratic terms come from the
sextupole kick, each divided by its denominator. [`driving_terms`](@ref) lists
them, with the resonance that each one drives, at the end of this page. At
``x_0`` the nonlinear terms turn ``w`` by about 0.1 rad away from ``z`` and
lengthen it by 2 percent, so the nonlinear action ``|w|^2/2``
([`action`](@ref)) exceeds the linear one, 0.02, by about 5 percent:

```@example tutorial
w(x0), action(ka, 1, x0)
```

Over one turn, ``w`` is multiplied by ``e^{2\pi i\nu + i\varphi(x)}``.
[`phase_advance`](@ref) gives the complex phase advance ``\varphi`` at a point:

```@example tutorial
φ = phase_advance(ka, 1, x0)
```

The real part is ``2\pi`` times the tune shift: ``-0.0086/2\pi = -0.00137``. The
linear detuning above accounts for most of it,
``-0.0648 \times 0.0209 = -0.00135``. The imaginary part measures how far
``|w|`` is from invariant: within the degree-9 polynomials, ``|w|`` changes by
the factor ``e^{-\operatorname{Im}\varphi}`` per turn, here by
``4 \times 10^{-8}``. Over one turn of the exact map it changes by more, because
the terms beyond degree 9 also count:

```@example tutorial
abs(w(f(x0))) / abs(w(x0)) - 1
```

[`tune`](@ref) is ``\nu + \operatorname{Re}\varphi/2\pi``, the tune of the orbit
through ``x_0`` computed from that single point. It agrees with the rotation of
``w`` over one turn of the exact map to ``4 \times 10^{-7}``:

```@example tutorial
tune(ka, 1, x0), angle(w(f(x0)) / w(x0)) / 2π
```

## Tunes against amplitude

Now compare with tracking. Five estimates of the tune of the orbit through
``(a, 0)``:

- **NAFF** on 4096 tracked turns is the reference. [`tune_naff`](@ref) takes the
  turn-by-turn signal ``x - ip`` of an orbit and finds its main frequency with a
  windowed Fourier transform, refined well beyond the FFT resolution of
  ``1/4096`` (numerical analysis of fundamental frequencies).
- **Koopman, one point**: `tune(ka, 1, x)` from the starting point alone.
- **Koopman, averaged**: `tune(ka, 1, orb[1:64, :])`. Given a matrix of points,
  `tune` averages the pointwise tune over its rows, here the first 64 turns. The
  pointwise tune oscillates slightly with the angle around the orbit, because
  ``w`` is not an exact action-angle variable, and the average cancels most of
  the oscillation.
- **Normal form**: [`normal_form`](@ref) solves the same problem order by order,
  in the classical way. `tunes(nf, points)` returns its tunes (one per degree
  of freedom), averaged in the same way.
- **Invariant flow**: [`invariant_flow_tunes`](@ref) uses only the action
  ``|w|^2/2`` and one turn of the map, with no tracking.

The invariant flow needs a word of explanation. [`invariant`](@ref)`(ka, 1)`
returns the action ``K(x) = |w(x)|^2/2`` as an ordinary function of the
phase-space point. Used as a Hamiltonian, ``K`` generates a flow that moves a
point along its own contour, which is the invariant curve if ``K`` is
invariant. The flow time ``\tau`` that carries ``x_0`` to ``f(x_0)`` and the
time ``T`` that carries it once around the curve give the tune,
``\nu = \tau/T`` (Danilov's formula):

```@example tutorial
K = invariant(ka, 1)                   # x ↦ |w(x)|²/2
r = invariant_flow_tunes(f, K, x0)
```

`tunes` is ``\tau/T``. `residuals` are the phase-space mismatches of the
one-turn solution and of the closed loop. The first is about ``10^{-7}``
because ``K`` is only approximately invariant: ``f(x_0)`` lies slightly off the
contour of ``K`` through ``x_0``, so the flow can only come close to it.

The comparison, as differences from NAFF:

```@example tutorial
nf = normal_form(m)
println("  a     NAFF 4096     Koopman   Koopman 64  normal f. 64  inv. flow   (difference from NAFF)")
for a in (0.05, 0.1, 0.2, 0.3, 0.4)
    x = [a, 0.0]
    orb = orbit(f, x, 4096)
    νn = tune_naff(orb)
    @printf("  %.2f  %.9f  %+.1e  %+.1e   %+.1e     %+.1e\n", a, νn,
            tune(ka, 1, x) - νn, tune(ka, 1, orb[1:64, :]) - νn,
            tunes(nf, orb[1:64, :])[1] - νn, invariant_flow_tunes(f, K, x).tunes[1] - νn)
end
```

The tune falls by about 0.006 over this range. At ``a = 0.05`` every method
agrees with NAFF to ``10^{-11}``, which also bounds the error of NAFF itself.
The Koopman and normal-form tunes follow the tracked tune to ``10^{-8}`` at
``a = 0.2`` and to ``10^{-6}`` at ``a = 0.3``; averaging over 64 turns gains a
factor of 2 to 4. The two methods solve the same equations (see
[The method](@ref)), so their errors are of the same size. The invariant flow
is less accurate at large amplitude, because it relies on ``|w|^2/2`` being
invariant along the whole curve, but it needs no tracking at all. The normal
form also gives the detuning coefficient ``\partial\nu/\partial J``
([`detuning`](@ref)); it is the number read from ``L_{12}`` above:

```@example tutorial
detuning(nf)
```

[`amplitude_scan`](@ref) makes the same comparison along a line of starting
points ``(a, 0)``, and returns a result that `plot` draws. With `map = f` it
tracks the exact map; without it, it would track the Taylor map of the
analysis. Each point is tracked for 1024 turns: NAFF uses the whole orbit, and
the Koopman and normal-form tunes are averaged over the first 64 turns. The
upper panel shows the tunes against the amplitude. The lower panel shows, on a
logarithmic scale, the relative fluctuation of each action along the tracked
orbit, defined in the next section:

```@example tutorial
scan = amplitude_scan(ka, 0.01:0.01:0.45; map = f, normal_form = nf)
plot(scan; figure = (size = (650, 560),))
```

## How invariant is the action?

An invariant, ``I \circ M = I``, is a Koopman eigenfunction with the
eigenvalue 1. The Koopman matrix leads to one by two routes, through two of
its subspaces. Each subspace is selected by its eigenvalue, the diagonal entry
of ``K`` that the monomials spanning it share:

- **the eigenvalue ``\lambda = e^{i\mu}``**, spanned by the monomials
  ``z|z|^{2k}``. It is the subspace of `ka.modes[1]` and gives ``w``, and
  ``|w|^2/2`` is the action used so far;
- **the eigenvalue 1**, spanned by the monomials ``|z|^{2k}``. Its functions are
  invariants themselves.

[`koopman_subspace`](@ref)`(ka, n)` returns the subspace of the eigenvalue
``\lambda^n``, with one integer ``n`` per degree of freedom: `[1]` selects
``e^{i\mu}`` and `[0]` selects 1. (With several degrees of freedom,
`koopman_subspace(ka, j)` is short for ``n = 1`` in degree of freedom ``j``
and 0 in the others.)

```@example tutorial
sμ = koopman_subspace(ka, [1])         # eigenvalue e^{iμ} = λ
```

```@example tutorial
s1 = koopman_subspace(ka, [0])         # eigenvalue 1
```

```@example tutorial
[exponents(b, i) for i in sμ.indices], [exponents(b, i) for i in s1.indices]
```

Up to degree 9 the subspace of 1 holds ``|z|^2, \dots, |z|^8``. The constant
is left out, since it is trivially invariant. The selection is that of the
diagonal of ``K``: a monomial ``z^a\bar z^b`` belongs to the subspace when its
factor ``\lambda^{a-b}`` equals the eigenvalue, within `tol` (default
``10^{-9}``). By hand:

```@example tutorial
λ = ka.K[2, 2]                          # the factor of z: e^{iμ}
with_eigenvalue(e) = [i for i in 2:size(ka.K, 1) if abs(ka.K[i, i] - e) < 1e-9]
with_eigenvalue(λ) == sμ.indices, with_eigenvalue(1) == s1.indices
```

On each subspace the map acts by its matrix `B`, ``\mathbf F \circ M = B\,\mathbf F``
for the functions ``\mathbf F`` = `functions`. For ``e^{i\mu}`` it is the
matrix ``B`` of the mode shown above, whose entries above the diagonal make the
tune depend on the amplitude. For 1 it is the identity to rounding, with no
such entries: each of the four functions is an invariant by itself.

```@example tutorial
sμ.B == mode.B, maximum(abs, s1.B - I)
```

Each subspace gives an action. In the subspace of ``e^{i\mu}`` the first
function is led by ``z``: it is ``w``, and ``|w|^2/2`` is `invariant(ka, 1)`,
the `K` used above. In the subspace of 1 the first function is real and led
by ``|z|^2 = 2J``. Half of it starts with the linear action ``J``, and
[`approximate_invariant`](@ref)`(ka, 1)` returns it.

```@example tutorial
Iμ(x) = abs2(sμ.functions[1](x)) / 2    # |w|²/2: the same as K
I1(x) = real(s1.functions[1](x)) / 2    # the same as approximate_invariant(ka, 1)
(Iμ(x0), K(x0)), (I1(x0), approximate_invariant(ka, 1)(x0))
```

Both start with ``J = 0.02`` and differ by terms of higher degree.
``|w|^2/2`` is a polynomial of degree 18, the square of one of degree 9, while
the eigenvalue-1 invariant has degree 9.

[`invariant_fluctuation`](@ref)`(g, orbit)` evaluates ``|g|`` at every turn of
an orbit and returns ``\mathrm{std}(|g|)/\mathrm{mean}(|g|)``, which vanishes
for an exact invariant. Four actions are compared below: the linear action
``|z|^2/2``, computed with `to_normal`; the two Koopman actions just built;
and the normal-form action ``|\zeta|^2/2``, where ``\zeta`` is the nonlinear
normal-form coordinate (`actions(nf, x)` returns one action per degree of
freedom):

```@example tutorial
linear_action(x) = abs2(only(to_normal(ka.normalization, x))) / 2
println("  a     linear |z|²/2  e^{iμ}: |w|²/2  eigenvalue 1  normal form |ζ|²/2")
for a in (0.05, 0.1, 0.2, 0.3)
    orb = orbit(f, [a, 0.0], 4096)
    @printf("  %.2f  %.1e        %.1e         %.1e       %.1e\n", a,
            invariant_fluctuation(linear_action, orb), invariant_fluctuation(Iμ, orb),
            invariant_fluctuation(I1, orb), invariant_fluctuation(x -> actions(nf, x)[1], orb))
end
```

The linear action varies by 2 to 11 percent along these orbits, the nonlinear
actions by orders of magnitude less. ``|w|^2/2`` and the normal-form action
agree with each other. Each doubling of the amplitude multiplies their
fluctuation by about 500 to 600, close to ``2^9 = 512``. That is the expected
scaling: the first terms the order-9 analysis misses have degree 10, a relative
correction of order ``a^9``. The eigenvalue-1 invariant fluctuates more, by a
factor of 6 at ``a = 0.05``, and each doubling multiplies its fluctuation by
about 260 to 330, close to ``2^8``. From the same map it is one order less
accurate, because it starts at degree 2 where ``w`` starts at degree 1 (see
[The method](@ref)).

[`phase_portrait`](@ref) draws the contours of ``|w|^2/2`` through the starting
points together with the tracked orbits. On the left, each orbit shows as a
dark line under its contour. On the right, the same contours are drawn over
the angle ``\arg w`` of the eigenfunction, which plays the role of the angle
variable ``\theta`` and increases smoothly once around each curve:

```@example tutorial
fig = Figure(size = (1000, 460))
plot(fig[1, 1], phase_portrait(ka, orbits[1:6]))
plot(fig[1, 2], phase_portrait(ka, orbits[1:6]; angle = true))
fig
```

Along a single orbit, [`action_angle`](@ref) plots the relative deviation of
each action from its mean against the angle at every turn. `linear = false`
leaves out the linear action, which varies far more than the nonlinear ones.
For an exact invariant the line would be flat. What remains, at the level of
``5 \times 10^{-6}``, has a five-fold pattern in the angle, the signature of the
nearby ``5\nu = 1`` resonance:

```@example tutorial
plot(action_angle(ka, orbit(f, x0, 500); normal_form = nf, linear = false))
```

## Convergence with the order

The truncation order ``N`` sets how many monomials, and hence how many terms of
``w``, the analysis has. Repeating it at several orders on the orbit through
``x_0 = (0.2, 0)`` shows whether the expansion converges there. The last column
is `min_denominator`:

```@example tutorial
ref = orbit(f, x0, 4096)
νref = tune_naff(ref)
println("  order  monomials  |ν - ν_NAFF|  fluctuation of |w|²/2  min denominator")
for n in 3:2:11
    k = koopman_analysis(TaylorMap(f, 2, n))
    @printf("  %5d  %9d  %.1e       %.1e                %.3f\n", n, size(k.K, 1),
            abs(tune(k, 1, ref[1:64, :]) - νref), invariant_fluctuation(invariant(k, 1), ref),
            k.modes[1].min_denominator)
end
```

The number of monomials is ``\binom{N + 2}{2}``. From order 3 to order 11 the
tune error falls by more than three orders of magnitude and the fluctuation of
the action by almost four. The smallest denominator steps down each time a new
resonance comes within reach of the analysis (a resonance of order ``n`` is
reached at order ``n - 1``): ``4\nu = 1`` (``\Delta = 0.14``) at order 3,
``5\nu = 1`` (``\Delta = 0.075``) by order 5, and ``9\nu = 2``
(``\Delta = 0.065``) by order 9. As long as it stays of order one, raising the
order helps. The expansion is asymptotic, though: the resonances of ever higher
order come ever closer to any tune, and at amplitudes where the motion is
locked to a resonance, in the islands, no polynomial ``w`` exists.

## The same matrix, other methods

The Koopman matrix has a subspace for every eigenvalue ``\lambda^n``, not
only the two used above: `koopman_subspace(ka, [2])`, for example, holds the
functions that rotate with the second harmonic
([Subspaces, Jordan chains and invariants](@ref)). The polynomial invariants of
eigenvalue 1 are one classical construction read from it. L. H. Yu's
square-matrix method is another: the Jordan form of ``K`` on the subspace of
``\lambda``, the `sμ` selected above ([`jordan_form`](@ref)). The five
monomials of that subspace form a single Jordan chain (`blocks [5]`). Its
first two functions ``w_0, w_1`` give the phase advance as ``-i w_1/w_0``:

```@example tutorial
jf = jordan_form(ka, sμ)               # square-matrix method; jordan_form(ka, 1) is the same
```

```@example tutorial
w0, w1 = jf.functions[1], jf.functions[2]
-im * w1(x0) / w0(x0) ≈ φ
```

The square-matrix phase advance equals the Koopman phase advance ``\varphi``:
it is the same chain, ``w_1 = Lw``.

## Where the expansion stops

[`resonance_table`](@ref) lists the resonances ``n\nu = k`` closest to the
working point. Each row gives the resonance vector `n`, its order
``\sum |n_j|``, and the distance ``\Delta = |n\nu - k|``:

```@example tutorial
resonance_table(ka; max_order = 6, nmax = 3)
```

The nearest low-order resonance of ``\nu = 0.215`` is ``5\nu = 1``, at
``\Delta = 0.075``; ``\nu = 0`` is the integer resonance.

[`driving_terms`](@ref) ranks the terms of the eigenfunction by size at a given
amplitude. In each row, `exponents` ``(a, b)`` is the monomial
``z^a\bar z^b`` of ``w``, `coefficient` is its coefficient, and `n` is the
resonance that the term drives: the term rotates with ``n\nu`` relative to
``z``. `denominator` is ``|\lambda^{a-b} - \lambda| = 2\sin(\pi\Delta)``, the
divisor that produced the term, and `size` is the term relative to the linear
term when ``|z|`` equals `amplitude`:

```@example tutorial
driving_terms(ka, 1; amplitude = 0.3, nmax = 3)
```

At ``|z| = 0.3`` the largest terms are the three quadratic ones seen earlier,
direct products of the sextupole kick: ``z\bar z`` and ``z^2`` with the
denominator ``2\sin(\pi\nu) = 1.25`` of the integer resonance, and ``\bar z^2``
with the denominator ``1.80`` of the third-integer resonance ``3\nu = 1``
(``\Delta = 0.355``). All are far from their resonances. Near ``\nu = 1/3`` the
``\bar z^2`` term would grow without bound, and
[Normal forms and resonances](@ref) shows how to handle that case.

Beyond ``a \approx 0.47`` the starting points lie in the island chain of the
first figure, in its chaotic layer or inside the islands, and the tracked tune
locks to ``1/5``. A non-resonant eigenfunction cannot describe islands. In the
scan below, the normal-form tune leaves the tracked one, the Koopman tune
stays near it only by chance, and the fluctuation of both nonlinear actions
rises to that of the linear action. The particle started at ``a = 0.5`` is
lost (the gap in the lower panel):

```@example tutorial
wide = amplitude_scan(ka, 0.02:0.02:0.6; map = f, normal_form = nf)
plot(wide; figure = (size = (650, 560),))
```

## What to check in your own analysis

The same checks apply to any map, including a lattice:

| Question | How to check | Here |
|:---|:---|:---|
| Was the linear algebra solved correctly? | [`koopman_residual`](@ref)`(ka, j)` | ``4 \times 10^{-16}`` |
| Is a resonance too close? | `ka.modes[j].min_denominator`, [`resonance_table`](@ref), [`working_point_diagram`](@ref) | 0.406, from ``9\nu = 2`` |
| Is the action invariant along the real motion? | [`invariant_fluctuation`](@ref)`(invariant(ka, j), orbit)`, against the linear action | ``3 \times 10^{-6}`` against ``7 \times 10^{-2}`` at ``a = 0.2`` |
| Does the tune match tracking? | [`tune`](@ref)`(ka, j, orbit[1:64, :])` against [`tune_naff`](@ref)`(orbit)`, or [`amplitude_scan`](@ref) | ``2 \times 10^{-8}`` at ``a = 0.2`` |
| Has the expansion converged? | repeat at orders ``N \pm 2`` | the errors fall with the order |

Where to go next:

- [The method](@ref) derives each step of this page.
- The *Guide* pages cover each task in more depth.
  [Koopman eigenfunctions](@ref) covers several degrees of freedom and the
  eigenfunction map, [Normal forms and resonances](@ref) keeping a resonance
  in the analysis, and [Lattices with TrackPad](@ref) the same analysis for an
  accelerator lattice.
- [Conventions and limitations](@ref) says what the perturbative method can
  and cannot describe.
