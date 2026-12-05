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
|---|---|---|
| `order` | `order(m)` | analyse at a lower truncation order than the map's |
| `resonances` | `[]` | integer vectors ``\mathbf r`` (one entry per degree of freedom) with ``\mathbf r\cdot\boldsymbol\nu`` near an integer, whose terms are kept instead of divided by small denominators; see [Normal forms and resonances](@ref) |
| `tol` | `1e-9` | two Koopman eigenvalues closer than this count as equal |
| `normalization` | `linear_normalization(m)` | a precomputed [`LinearNormalization`](@ref), to fix the choice of modes for equal tunes |

## Per-point quantities

For degree of freedom `j` and a phase-space point `x`:

| Function | Value |
|---|---|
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
