# Koopman eigenfunctions

[`koopman_analysis`](@ref) is the central function of the package. It takes a
real [`TaylorMap`](@ref) about a linearly stable fixed point and returns a
[`KoopmanAnalysis`](@ref) with one [`KoopmanMode`](@ref) per degree of
freedom. [The method](@ref) explains the construction; this page is about
using it.

```@example koopman
using Konda
F = henon_map_4d(0.21, 0.31)              # two degrees of freedom
ka = koopman_analysis(TaylorMap(F, 4, 7))
```

## Options

| Keyword | Default | Meaning |
|:---|:---|:---|
| `order` | `order(m)` | analyse at a lower truncation order than the map's |
| `resonances` | `[]` | integer vectors ``\mathbf r`` (one entry per degree of freedom) with ``\mathbf r\cdot\boldsymbol\nu`` near an integer, whose terms are kept instead of divided by small denominators; see [Normal forms and resonances](@ref) |
| `tol` | `1e-9` | two Koopman eigenvalues closer than this count as equal |
| `normalization` | `linear_normalization(m)` | a precomputed [`LinearNormalization`](@ref), to fix the choice of modes for equal tunes |

## Per-point quantities

For degree of freedom `j` and a phase-space point `x`:

| Function | Value |
|:---|:---|
| `eigenfunction(ka, j)` | the polynomial ``w_j \approx \sqrt{2J_j}\,e^{i\theta_j}`` (a complex `PolyFunction`) |
| `action(ka, j, x)`, `actions(ka, x)` | ``\lvert w_j(x)\rvert^2/2`` |
| `tune(ka, j, x)`, `tunes(ka, x)` | ``\nu_j + \operatorname{Re}\varphi_j(x)/2\pi`` |
| `phase_advance(ka, j, x)` | the complex excess phase advance ``\varphi_j(x)`` |
| `invariant(ka, j)` | the function ``x \mapsto \lvert w_j(x)\rvert^2/2``, differentiable with ForwardDiff |
| `chain_function(ka, j, k)` | ``L^k w_j``, the ``k``-th function of the Jordan chain |

```@example koopman
x = [0.05, 0.0, 0.03, 0.0]
tunes(ka, x)
```

```@example koopman
actions(ka, x)
```

## Averaging over an orbit

The tune from a single point carries a small dependence on the angle, the
residual of the truncation. Passing the first turns of a tracked orbit
averages it out; 64 turns are usually enough:

```@example koopman
orb = orbit(F, x, 2048)
tunes(ka, orb[1:64, :])
```

```@example koopman
[tune_naff(orb, j) for j in 1:2]          # tracking for comparison
```

## All degrees of freedom at once: `eigenfunction_map`

[`eigenfunction_map`](@ref)`(ka)` collects the eigenfunctions of every degree
of freedom, with their derivatives, into one map
``z \mapsto \mathbf w(z) = (w_1(z), \dots, w_n(z))``:

```@example koopman
W = eigenfunction_map(ka)
W(x)
```

[`from_eigenfunctions`](@ref) inverts it by Newton's method. Given the moduli
(the actions) and the angles, it returns the phase-space point; for example
the point on the same approximate torus as `x` with both angles turned:

```@example koopman
q = from_eigenfunctions(W, W(x) .* cis.([π / 2, π]))
q.converged, actions(ka, q.point) - actions(ka, x)
```

This is how to start orbits at chosen actions and angles, or to draw an
approximate torus. ``\mathbf w`` is a polynomial, so far from the origin it
need not be one-to-one, and Newton can fail or find another solution; pass a
nearby point already found as `guess` when stepping along a curve.

## The convergence map

[`convergence_metric`](@ref)`(M, W, z0)` constructs the invariant torus of `M`
through `z0` by iteration in the angles of ``\mathbf w`` (see
[The method](@ref theory-convergence)) and returns its convergence metric
``C``, the rotation numbers of the torus and the residual of each iteration.
Here it is along ``x = y``, with the tunes against NAFF:

```@example koopman
for a in (0.05, 0.10, 0.15, 0.20)
    z = [a, 0.0, a, 0.0]
    c = convergence_metric(F, W, z)
    o = orbit(F, z, 4096)
    println("a = ", a, ":  C = ", round(c.metric; sigdigits = 2), ",  tune error ",
            round(maximum(abs, c.tunes - [tune_naff(o, 1), tune_naff(o, 2)]); sigdigits = 2))
end
```

Up to ``a = 0.15``, ``C`` stays below ``10^{-9}`` and the tunes agree with
NAFF. The torus is that of `F` itself, not of the truncated
``\mathbf w``: at ``a = 0.15`` the tunes of ``\mathbf w`` averaged over 64
turns are off by ``10^{-5}``, those of the torus by ``10^{-7}``, a limit set by
the 17 angles per degree of freedom (`n = 33` gives more accurate tunes).

At ``a = 0.2`` the iteration stalls, yet the orbit is regular: the NAFF tunes
of the two halves of 4096 turns agree to ``2 \times 10^{-8}``. There the order-7
series of ``\mathbf w`` is past its radius of convergence, which the nearby
resonance ``3\nu_1 - 2\nu_2 = 0`` keeps small (see below), and it no longer
parametrises the torus; an order-5 ``\mathbf w`` with `n = 33` converges. A
large ``C`` therefore means either that there is no torus or that ``\mathbf w``
cannot describe it; check against tracking before reading it as chaos.

Evaluated on a grid of starting points, ``C`` is the convergence map, an
indicator of regular motion that costs 20 iterations of one turn per point of
the ``17 \times 17`` grid of angles.

## Checking an analysis

Three numbers tell whether an analysis can be trusted:

- `koopman_residual(ka, j)`: the algebraic residual of ``WK = BW``. It is at
  rounding level unless something is badly wrong.
- `ka.modes[j].min_denominator`: the smallest ``|\lambda^\alpha - \lambda_j|``
  divided by. Values well below 0.1 mean a nearby resonance: the series then
  converges only at small amplitude, unless the resonance is passed in
  `resonances`.
- [`invariant_fluctuation`](@ref) of ``w_j`` along a tracked orbit: the relative
  spread of ``|w_j|``, which is zero for an exact invariant. Compare it with the
  linear coordinate to see what the nonlinear analysis gains.

```@example koopman
koopman_residual(ka, 1), ka.modes[1].min_denominator, ka.modes[2].min_denominator
```

Both modes report 0.063, which is ``2\sin(\pi \cdot 0.01)``: the working point
is 0.01 away from a fifth-order resonance, which [`resonance_table`](@ref)
identifies as ``3\nu_1 - 2\nu_2 = 0``:

```@example koopman
first(resonance_table(ka; max_order = 5))
```

At the small amplitude used here the series still converges well, as the
fluctuation below shows; at larger amplitude this resonance limits it first.

```@example koopman
z1(x) = to_normal(ka.normalization, x)[1]          # the linear normal coordinate
invariant_fluctuation(z1, orb), invariant_fluctuation(eigenfunction(ka, 1), orb)
```

## The fields

A `KoopmanAnalysis` keeps the intermediate objects, which are useful for
building new methods on top of the same matrix:

- `ka.map`: the real Taylor map, `ka.normalization`: its linear normal
  coordinates;
- `ka.G`: the map in complex normal coordinates
  ``(z_1, \bar z_1, z_2, \bar z_2, \dots)``, with an exactly diagonal linear part;
- `ka.K`: the Koopman matrix of `ka.G`, exactly upper triangular;
- `ka.modes[j]`: the subspace of degree of freedom `j`, with `W`, `B`,
  `L = log(B/λ)`, the monomial `indices` spanning it and the polynomials `w`
  and `p` (the phase advance is ``-ip/w``).

Rows of `W` and `K` are coefficients in complex normal coordinates. To get a
polynomial of the original phase-space point use the functions above, or
[`koopman_subspace`](@ref), whose `functions` are already converted.
