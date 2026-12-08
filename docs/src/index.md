# Konda.jl

**K**oopman **O**perator for **N**onlinear **D**ynamics in **A**ccelerators.

Konda studies the nonlinear one-turn map ``M`` of a circular accelerator, or of
any area-preserving map, through its *Koopman operator*

```math
(U f)(z) = f(M(z)),
```

the linear operator that advances functions of phase space (observables)
instead of particles. Expanded on polynomials, ``U`` becomes a matrix, and
linear algebra on that matrix gives the quantities that otherwise need long
tracking or a normal-form code:

- approximate **action-angle variables**: the Koopman eigenfunctions
  ``w_j \approx \sqrt{2J_j}\, e^{i\theta_j}``,
- **amplitude-dependent tunes** at any phase-space point, from a single map
  evaluation,
- **approximate invariants** and a measure of how far they are from exact,
- **nonlinear normal forms** and detuning coefficients,
- **resonance** tables and the driving terms that distort the tori,
- **frequencies from invariants** by Hamiltonian flows (Danilov's formula and
  its extension to several degrees of freedom),
- **single invariant tori**, solved to rounding as Fourier series, including
  the lower-dimensional tori of a resonance and their transverse stability.

The map is a truncated Taylor map, expanded from any Julia function or computed
from a [TrackPad.jl](https://github.com/MSU-Beam-Dynamics/TrackPad.jl) lattice.
Tracking, NAFF, frequency maps, Lyapunov exponents, a data-driven (EDMD)
Koopman matrix and least-squares fitted invariants are included as references,
and every result can be drawn with Makie or Plotly.

## Installation

Konda needs Julia 1.12 or later. It depends on
[PolySeries.jl](https://github.com/MSU-Beam-Dynamics/PolySeries.jl), which is
not registered yet; the `[sources]` section of Konda's `Project.toml` fetches it
from GitHub, so a development install is enough:

```julia
using Pkg
Pkg.develop(path = "path/to/Konda")
Pkg.add(url = "https://github.com/MSU-Beam-Dynamics/TrackPad.jl")   # optional: lattices
Pkg.add("CairoMakie")                                               # optional: figures
```

TrackPad, Makie and PlotlyBase are weak dependencies. The code that uses them
loads only when they are loaded, so a session without them stays light.

## A first analysis

The Hénon map, a thin sextupole kick followed by a rotation with tune
``\nu = 0.215``, is the standard test case:

```@example index
using Konda

f  = henon_map(0.215)          # (x, p) ↦ R(2πν)(x, p - x²)
m  = TaylorMap(f, 2, 9)        # its Taylor map: 2 variables, order 9
ka = koopman_analysis(m)
```

At the point ``x = 0.2,\ p = 0`` the Koopman eigenfunction gives the tune and
the action directly:

```@example index
x = [0.2, 0.0]
tune(ka, 1, x), action(ka, 1, x)
```

Tracking the same particle for 4096 turns and measuring its frequency with NAFF
gives the same tune, to within ``10^{-7}``:

```@example index
orb = orbit(f, x, 4096)
tune_naff(orb)
```

and the modulus of the eigenfunction stays constant along the tracked orbit to
about one part in a million:

```@example index
invariant_fluctuation(eigenfunction(ka, 1), orb)
```

## The package at a glance

![The one-turn map f is either expanded into a Taylor map, for the Koopman analysis, the normal form and the subspace methods, or iterated, for tracking, invariant flows, invariant tori and EDMD; both sides feed the plots.](assets/overview.svg)

Everything starts from the one-turn map `f`, and the package splits into two
halves according to what they do with it:

- **Expand** (left, blue). [`TaylorMap`](@ref) expands `f` about its fixed
  point to a chosen order, and the analyses are linear algebra on that
  polynomial map: tunes, actions and invariants at any point, normal forms and
  resonance information, all without tracking. They are accurate away from
  resonances and within the radius where the expansion converges.
- **Iterate** (right, orange). These functions use `f` itself. Tracking and
  NAFF are the reference against which the expansion is checked. Invariant
  flows and invariant tori are non-perturbative and take the eigenfunctions
  and invariants of the analysis as input or as a first guess (the dashed
  arrows). EDMD fits a Koopman matrix to tracking data.

The plot data at the bottom combine the two halves:
`amplitude_scan(ka, amplitudes; map = f)`, for example, tracks points with `f`
and compares the tunes and invariants of the analysis with the tracking. The
names are those of the example above: `f` is the map, `m` its Taylor map and
`ka` its Koopman analysis. Each box is the subject of a guide page:

| Box | Guide page |
|:---|:---|
| The one-turn map (model maps); Maps and observables | [Maps and observables](guide/maps.md) |
| The one-turn map of a lattice | [Lattices with TrackPad](guide/lattices.md) |
| Koopman eigenfunctions | [Koopman eigenfunctions](guide/koopman.md) |
| Normal forms and resonances | [Normal forms and resonances](guide/normalform.md) |
| Subspaces, Jordan chains and invariants | [Subspaces, Jordan chains and invariants](guide/subspaces.md) |
| Tracking and NAFF; EDMD and fitted invariants | [Tracking, NAFF and EDMD](guide/tracking.md) |
| Invariant flows | [Invariant flows](guide/flows.md) |
| Invariant tori | [Invariant tori](guide/tori.md) |
| Plotting | [Plotting](guide/plotting.md) |

## Where to go next

| If you want to | Read |
|:---|:---|
| see every tool on one example, with figures | [Tutorial: the Hénon map](@ref) |
| understand what is computed and why it works | [The method](@ref) |
| do a specific task | the pages under *Guide* |
| know the coordinate and sign conventions, and what is out of scope | [Conventions and limitations](@ref) |
| find your way around the source code | [How the code is organised](@ref) |
| look up a function | [API reference](@ref) |

## References

- Y. Li, D. Xu, Y. Hao, *Construction of approximate invariants for
  nonintegrable Hamiltonian systems*, Phys. Rev. Accel. Beams **28**, 074001
  (2025).
- D. Xu, Y. Li, Y. Hao, S. Nagaitsev, *Frequency Extraction from Invariant
  Flows*, [arXiv:2512.16060](https://arxiv.org/abs/2512.16060).
- L. H. Yu, *Analysis of nonlinear dynamics by square matrix method*, Phys.
  Rev. Accel. Beams **20**, 034001 (2017).
