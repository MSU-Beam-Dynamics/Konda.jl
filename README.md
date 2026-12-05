# Konda.jl

**K**oopman **O**perator for **N**onlinear **D**ynamics in **A**ccelerators.

Konda analyses the nonlinear one-turn map $M$ of an accelerator through its
Koopman operator, the linear operator $(Uf)(z) = f(M(z))$ that advances
observables instead of particles. From a Taylor map it computes approximate action-angle
variables, amplitude-dependent tunes, approximate invariants, normal forms and
resonance information, without long-term tracking.

The Taylor map comes from any Julia function, expanded with [PolySeries.jl](https://github.com/MSU-Beam-Dynamics/PolySeries.jl), or from a
[TrackPad.jl](https://github.com/MSU-Beam-Dynamics/TrackPad.jl) lattice.

## Installation

Konda needs Julia ≥ 1.12. PolySeries and TrackPad are not registered yet;
`[sources]` in `Project.toml` takes them from their GitHub repositories, so no
local checkouts are needed:

```julia
using Pkg
Pkg.develop(path = "path/to/Konda")      # fetches PolySeries from GitHub
Pkg.add(url = "https://github.com/MSU-Beam-Dynamics/TrackPad.jl")   # optional, only for lattices
```

TrackPad is a weak dependency, so an environment that uses lattices adds it
explicitly, by URL until it is registered. `Pkg.test()` fetches it on its own.

## Quick start

```julia
using Konda

f  = henon_map(0.215)            # (x, p) ↦ R(2πν)(x, p - x²)
m  = TaylorMap(f, 2, 9)          # Taylor map of 2 variables to order 9
ka = koopman_analysis(m)

w = eigenfunction(ka, 1)         # w(x, p) ≈ √(2J) exp(iθ), a complex polynomial
x = [0.2, 0.0]
action(ka, 1, x)                 # approximate invariant |w|²/2
tune(ka, 1, x)                   # amplitude-dependent tune at x

orb = orbit(f, x, 4096)          # compare with tracking
tune_naff(orb)                   # 0.213631332
tune(ka, 1, orb[1:64, :])        # 0.213631353  (average over 64 turns)
invariant_fluctuation(w, orb)    # 1.6e-6: |w| is constant along the orbit
```

A lattice works the same way once TrackPad is loaded:

```julia
using Konda, TrackPad

m  = TaylorMap(ring, beam; order = 5)   # 4-D map about the closed orbit; dp = … for off-momentum
ka = koopman_analysis(m)
nf = normal_form(m)

M   = transverse_map(ring, beam)        # the tracked map on deviations from the closed orbit
orb = Konda.orbit(M, [2e-3, 0, 1e-3, 0], 2048)
tunes(ka, orb[1:64, :])                 # agrees with NAFF on the tracked orbit
detuning(nf)                            # ∂νⱼ/∂Jₖ
```

A lattice file goes through one of TrackPad's readers first, for MAD-X or for
PALS (the YAML-based Particle Accelerator Lattice Standard):

```julia
ring, beam = read_madx("ring.madx"; periodic = true)   # TrackPad
ring, beam = read_pals("ring.yaml")                    # TrackPad; a ring needs `periodic: true` on its BeamLine
m  = TaylorMap(ring, beam; order = 5)                  # TPSA one-turn map → Konda
ka = koopman_analysis(m)
```

Runnable versions are in [`examples/`](examples/); `examples/madx_lattice.jl`
and `examples/pals_lattice.jl` take a lattice file and an order on the command
line. Without arguments both analyse the same FODO cell, the PALS one from
[`examples/data/fodo.pals.yaml`](examples/data/fodo.pals.yaml).
[`examples/henon.jl`](examples/henon.jl) goes through every analysis tool on
the Hénon map and compares the methods with each other and with tracking.
[`examples/plotting.jl`](examples/plotting.jl) draws each plot type of the
next section with Makie or Plotly. It runs in the environment
`examples/Project.toml`, which takes Konda from this repository and adds
CairoMakie.

## Documentation

The full documentation is a [Documenter](https://documenter.juliadocs.org)
site in [`docs/`](docs/): a tutorial with figures, the method, guides by task,
the conventions, a tour of the source code and the API reference. Build it with

```sh
julia --project=docs -e 'using Pkg; Pkg.instantiate()'   # once
julia --project=docs docs/make.jl                        # then open docs/build/index.html
```

On GitHub, the [Documentation workflow](.github/workflows/Documentation.yml)
builds the site for every pull request and publishes it to GitHub Pages from
`main` and from release tags.

The pages are Markdown in [`docs/src/`](docs/src/), so they can also be read
on GitHub, but without the computed outputs and figures and with the
mathematics as LaTeX source. [`AGENTS.md`](AGENTS.md) summarises the
commands, layout, conventions and pitfalls for AI coding agents and new
contributors.

## Plotting

Six functions turn an analysis or a tracking study into a plot-ready result. They need no
plotting package, and their fields are plain arrays:

| Function | Result | Figure |
|---|---|---|
| `amplitude_scan(ka, amplitudes; map, normal_form)` | `AmplitudeScan` | tunes from the Koopman analysis, the normal form and NAFF on tracking, and the invariant fluctuation, against the starting amplitude |
| `phase_portrait(ka, orbits; angle)` | `PhasePortrait` | tracked orbits on the contours of the Koopman action, optionally over the eigenfunction angle $\arg w$ |
| `tune_diagram(ka; footprint, max_order)` | `TuneDiagram` | resonance lines, the working point and tune footprints |
| `working_point_diagram(ka; max_order)` | `WorkingPointDiagram` | the distance $\Delta$ of every tune from its nearest resonance, shaded over the tune plane (or drawn along the tune axis), with the working point and its nearest resonances marked: for choosing a working point |
| `action_angle(ka, orbit; normal_form)` | `ActionAngle` | relative deviation of each action from its mean against its angle along one orbit |
| `frequency_map(M, points; nturns)` | `FrequencyMap` | frequency map analysis: the change $\log_{10}\lvert\Delta\nu\rvert$ of the NAFF tunes between the two halves of each tracked orbit, over the starting points and in the tune plane with the resonance lines |

Load [Makie](https://docs.makie.org) (with any backend) or
[PlotlyBase](https://github.com/sglyon/PlotlyBase.jl) /
[PlotlyJS](https://github.com/JuliaPlots/PlotlyJS.jl), and `plot` draws the
result as a complete figure with labelled axes and a legend:

```julia
using Konda, CairoMakie

f  = henon_map(0.215)
m  = TaylorMap(f, 2, 9)
ka = koopman_analysis(m)

scan   = amplitude_scan(ka, 0.01:0.01:0.45; map = f, normal_form = normal_form(m))
orbits = [orbit(f, [a, 0.0], 1000) for a in 0.05:0.05:0.4]

plot(scan)                                   # tunes over invariant fluctuation
plot(phase_portrait(ka, orbits))             # orbits on the invariant contours
plot(working_point_diagram([0.21, 0.31]))    # room around a working point

fig = Figure(size = (1100, 500))             # results as parts of a larger figure
plot(fig[1, 1], scan)
plot(fig[1, 2], phase_portrait(ka, orbits; angle = true))

ax = Axis(Figure()[1, 1])                    # one panel into an existing axis:
plot!(ax, scan; panel = (2, 1))              # row 2 (fluctuation), column 1
```

```julia
using Konda, PlotlyJS                        # or PlotlyBase: Plot(scan)
plot(scan)                                   # interactive, values on hover
```

Both engines draw the same panels with the same colours. With both loaded in
one session the names clash: write `Makie.plot(scan)` or
`PlotlyBase.Plot(scan)`.

Lattices work the same way: pass `map = transverse_map(ring, beam)` to
`amplitude_scan`, and give the scan direction a small component in the other
plane (`direction = [1, 0, 0.01, 0]`) so that both tunes are defined along it.
Several scans make a footprint:
`tune_diagram(ka; footprint = [scan_x, scan_y, scan_xy])`. To choose the
working point itself, `working_point_diagram(ka; max_order = N + 1)` shades the
tune plane by the distance from the nearest resonance of order up to `N + 1`,
the resonances an order-`N` analysis can divide by, and marks the resonances
closest to the working point.
[`examples/plotting.jl`](examples/plotting.jl) draws every figure with either
engine. Makie and PlotlyBase are weak dependencies: the plotting code loads
only when one of them is loaded.

## What is in the package

| | |
|---|---|
| **Maps** | `TaylorMap` from a function, from PolySeries polynomials or from a TrackPad lattice; `compose`, `inverse`, `restrict`, `change_coordinates`; `PolyFunction` observables |
| **Linear normalisation** | `linear_normalization`: complex normal coordinates $z_j$ with $\lvert z_j \rvert^2 = 2J_j$, coupled and equal-tune cases included |
| **Koopman operator** | `koopman_matrix` on the monomial basis; `koopman_analysis` for the (generalised) eigenfunctions; `eigenfunction`, `chain_function`, `phase_advance`, `tune(s)`, `action(s)`, `invariant`; `eigenfunction_map` (all $w_j$ as one map $z \mapsto \mathbf w(z)$) and its inverse `from_eigenfunctions` |
| **Koopman subspaces** | `koopman_subspace(ka, n)` for any eigenvalue $\lambda^n$; `jordan_form` (square-matrix Jordan chains at $e^{i\mu_j}$); `approximate_invariants`, `approximate_invariant` (polynomial invariants at eigenvalue 1) |
| **Normal form** | `normal_form`: transformation $A$, its inverse and the resonant map $N$; `normal_coordinates`, `tunes`, `actions`, `detuning` |
| **Resonances** | `resonance_table` (nearest resonances of a working point), `driving_terms` (largest terms of an eigenfunction with their resonance and denominator), `resonances = …` to keep near-resonant terms |
| **Frequencies from invariants** | `invariant_flow_tunes`: tunes from one or several invariants by Hamiltonian flows (Danilov's formula and its multi-dimensional extension); `hamiltonian_flow` |
| **Convergence map** | `convergence_metric`: the invariant torus through a point, iterated in the eigenfunction angles, with its convergence metric $C$ and rotation numbers (Wan and Hao) |
| **Invariant tori** | `InvariantTorus`: a torus as a Fourier series in its angles, fitted to a function, an orbit or points; `invariant_torus`: the torus solved by Gauss–Newton collocation, through a point or, for the lower-dimensional tori of a resonance, under given conditions; `torus_error`, `torus_deviation` (against tracking), `transverse_growth` (the growth rate of each transverse degree of freedom: elliptic or hyperbolic) |
| **Reference tools** | `orbit`, `survives`, `dynamic_aperture`, `naff`, `tune_naff` (one plane or several), `tune_difference` (tune differences modulo 1, in $(-1/2, 1/2]$), `lyapunov_exponent` (finite-time, from the tangent map), `invariant_fluctuation`, `edmd_matrix` (data-driven Koopman matrix on the same basis, block upper triangular like the Taylor-map matrix), `fit_invariant` (least-squares invariant over a sample, alone or as high-degree corrections to a square-matrix invariant) |
| **Models** | `henon_map`, `henon_map_4d`, `sextupole_octupole_map`, `cubic_map`, `mcmillan_map`, `mcmillan_map_4d` and their invariants |
| **Plotting** | `amplitude_scan`, `phase_portrait`, `tune_diagram`, `working_point_diagram`, `action_angle`, `frequency_map`: plot-ready results that `plot` draws with Makie or PlotlyBase/PlotlyJS |

Every exported name has a docstring (`?koopman_analysis`).

## The method in brief

Write the map in the complex normal coordinates of its linear part, where the
linear map multiplies $z_j$ by $\lambda_j = e^{2\pi i \nu_j}$. On the monomials
up to the truncation order the Koopman operator is an upper triangular matrix
$K$ with $\lambda^\alpha$ on its diagonal, and an observable with coefficient
row $c$ is advanced by $c \mapsto cK$. The eigenvalue $\lambda_j$ is degenerate:
every monomial $z_j |z_1|^{2a} |z_2|^{2b} \cdots$ shares it. Konda builds the
left invariant subspace $W$ for that eigenvalue,

$$
W K = B W, \qquad B = \lambda_j \exp(L),
$$

so the polynomials $w = W\mathbf{m}$, where $\mathbf{m}$ is the vector of
monomials, obey $w \circ M = Bw$. The leading one, $w_j$, is the Koopman
eigenfunction: its modulus is an approximate invariant and its phase advances
by $2\pi\nu_j + \varphi_j$ per turn, with $i\varphi_j = (Lw)_j / w_j$. The real
part of $\varphi_j$ gives the tune shift with amplitude, and its imaginary part
measures how far the torus is from invariant. This is the square-matrix construction,
read as a Koopman eigenproblem.

`normal_form` solves the same problem the classical way, order by order, and
the two agree where both converge. `invariant_flow_tunes` goes the other way:
given invariants (exact, or the approximate `invariant(ka, j)`), it finds the
flow times that reproduce one turn and those that close on the torus, and
returns $\nu = T^{-1}\tau$.

## A cohort of methods, and how they relate

Konda is meant to host several methods side by side, so that they can be
compared on the same map and their relations tested. All of the perturbative
ones below are statements about one object, the Koopman matrix $K$ in complex
normal coordinates:

| Method | In Koopman terms | Function |
|---|---|---|
| Square-matrix method (Yu) | Jordan form of $K$ on the subspace of $e^{i\mu_j}$: $UK = e^{i\mu + \tau} U$, chain $w_0, w_1, \dots$ | `jordan_form` |
| Koopman eigenfunction | the same subspace, $WK = BW$, phase advance from $\log(B/\lambda)$ without a Jordan basis | `koopman_analysis` |
| Polynomial approximate invariants | the subspace of the eigenvalue 1 | `approximate_invariants` |
| Normal form | order-by-order conjugation $A \circ N = G \circ A$; $A^{-1}$ holds the same eigenfunctions | `normal_form` |
| Harmonics and resonance lines | the subspace of $\lambda^n$ for any integer vector $n$ | `koopman_subspace` |
| Invariant flows | frequencies from given invariants, no expansion | `invariant_flow_tunes` |
| Convergence map (Wan and Hao) | the torus of the map itself, iterated in the angles of the eigenfunctions $\mathbf w$; $K$ enters only through $\mathbf w$ | `convergence_metric` |
| Invariant tori by collocation | the torus of the map itself, $M^q(z(\theta)) = z(\theta + 2\pi\nu)$, as a Fourier series solved by Gauss–Newton; $K$ enters only through the first guess | `invariant_torus` |
| EDMD | $K$ fitted to tracking data on the same basis, with the blocks below the diagonal fixed at zero | `edmd_matrix` |
| Fitted invariants | the eigenvalue 1, fitted by least squares over a sample of points instead of expanded at the fixed point | `fit_invariant` |

Relations the test suite checks numerically, for a map truncated at order $n$:

- The longest Jordan chain of the $e^{i\mu_j}$ subspace, started from the
  function with linear part $z_j$, is the chain $L^k w$ of the Koopman
  analysis: the $w_0$, $w_1$ of the square-matrix method give the same phase
  advance $-i w_1/w_0$ to rounding. One degree of freedom has a single Jordan
  block; two have several (4, 3, 2, 1 for the 4-D Hénon map at order 7).
- The eigenvalue-1 subspace has **no** Jordan block away from resonances:
  $B = I$ to rounding, so every function in it is a polynomial with
  $f \circ M = f$ up to the truncation order. The one led by $|z_j|^2$ is a
  polynomial approximate invariant of degree $n$, while $|w_j|^2/2$ from the
  $e^{i\mu_j}$ subspace has degree $2n$; both label the same tori.
- From the same map the eigenvalue-1 invariant is **one order less accurate**
  than $|w_j|^2$. Both are exact up to terms of degree $n + 1$, but the
  invariant starts at degree 2 and $w_j$ at degree 1, so at amplitude $a$ the
  relative one-turn error grows as $a^{n-1}$ for the first and $a^n$ for the
  second (measured slopes 4.0 and 5.0 at order 5 on two lattices). The
  eigenvalue-1 invariant of order $n + 1$ and $|w_j|^2$ of order $n$ fluctuate
  equally along tracked orbits. At small amplitude the gap is large (a factor
  150 on a FODO cell at 1 mm); near the dynamic aperture it closes.

A new method fits in as a function of a `TaylorMap` or a `KoopmanAnalysis`
that returns `PolyFunction`s, which every diagnostic (`orbit`,
`invariant_fluctuation`, `invariant_flow_tunes`, `tune_naff`) accepts.

## Conventions

- Phase space is ordered $(x_1, p_1, x_2, p_2, \dots)$, and the map is expanded
  about a fixed point placed at the origin (`TaylorMap(f, nv, order; center = …)`
  shifts it there; the lattice constructor uses the closed orbit).
- $z_j = \hat x_j - i \hat p_j$ in normalised coordinates, so $|z_j|^2 = 2J_j$.
- Tunes are fractional and signed, in $(-1/2, 1/2]$: a tune of $0.7$ is
  reported as $-0.3$.
- $K_{ij}$ is the coefficient of monomial $j$ in the image of monomial $i$;
  eigenfunctions are left eigenvectors.

## Validation

`Pkg.test()` checks the package against tracking and published values:

- Hénon map (2-D and 4-D): Koopman and normal-form tunes against NAFF, to
  $10^{-9}$ at small amplitude.
- McMillan map, 2-D and 4-D: invariant-flow tunes against tracking and against
  Eq. (27) of arXiv:2512.16060, reproduced to $10^{-10}$. Its polynomial
  invariant is recovered exactly by `fit_invariant`, and the torus from
  `invariant_torus` has Danilov's tune to $10^{-12}$; with hyperbolic linear
  maps added in other planes, `transverse_growth` gives their exponents
  ($\log\frac{3 + \sqrt 5}{2}$, and $\log(2 + \sqrt 3)$ in a third plane) to
  $10^{-8}$, and 0 for a rotation.
- FODO ring with sextupoles through TrackPad: linear tunes, chromatic tune
  change, amplitude-dependent tunes against tracked NAFF ($10^{-8}$) and detuning
  coefficients against TrackPad's own (2 %).

## Scope and limitations

- The analysis is perturbative about a linearly stable fixed point. Accuracy
  falls off toward the dynamic aperture and near resonances; `min_denominator`
  on each mode and `invariant_fluctuation` along a tracked orbit are the
  diagnostics to watch.
- Lattice maps are 4-D transverse at fixed momentum. Synchrotron motion (6-D)
  and maps with parameters are not handled yet.
- Unstable fixed points and integer or half-integer linear tunes are rejected.
- With `resonances = …` the near-resonant terms are kept in the invariant
  subspace and in the normal form, but the resonant invariants (island
  structure, resonance widths) are not yet derived from them.
- The Koopman matrix is dense, $N \times N$ with $N = \binom{d + n}{d}$ for $d$
  variables at order $n$: 4-D order 9 has $N = 715$, 4-D order 13 has
  $N = 2380$.
- `naff` costs $O(T^2)$ for $T$ turns.

Planned next: resonant normal forms and island analysis, parameter-dependent
and 6-D maps, alternative Koopman bases and data-driven eigenfunctions, and
iterative refinement of the eigenfunctions beyond the Taylor radius.

## References

- Y. Li, D. Xu, Y. Hao, *Construction of approximate invariants for
  nonintegrable Hamiltonian systems*, Phys. Rev. Accel. Beams **28**, 074001
  (2025).
- D. Xu, Y. Li, Y. Hao, S. Nagaitsev, *Frequency Extraction from Invariant
  Flows*, [arXiv:2512.16060](https://arxiv.org/abs/2512.16060).
- L. H. Yu, *Analysis of nonlinear dynamics by square matrix method*, Phys.
  Rev. Accel. Beams **20**, 034001 (2017).

## License

MIT, see [LICENSE](LICENSE).
