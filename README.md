# Konda.jl

[![Documentation](https://img.shields.io/badge/docs-dev-blue.svg)](https://msu-beam-dynamics.github.io/Konda.jl/dev/)
[![Build documentation](https://github.com/MSU-Beam-Dynamics/Konda.jl/actions/workflows/Documentation.yml/badge.svg)](https://github.com/MSU-Beam-Dynamics/Konda.jl/actions/workflows/Documentation.yml)

**K**oopman **O**perator for **N**onlinear **D**ynamics in **A**ccelerators.

Konda analyses the nonlinear one-turn map $M$ of an accelerator, or of any
symplectic map, through its Koopman operator $(Uf)(z) = f(M(z))$, the linear
operator that advances observables instead of particles. From a truncated
Taylor map, expanded from any Julia function or computed from a
[TrackPad.jl](https://github.com/MSU-Beam-Dynamics/TrackPad.jl) lattice, it
computes approximate action-angle variables, amplitude-dependent tunes,
approximate invariants, normal forms, resonance information and invariant tori
without long-term tracking, and checks them against tracking.

**Documentation: <https://msu-beam-dynamics.github.io/Konda.jl/dev/>**, with a
tutorial, the method, guides by task and the API reference.

## Installation

Konda needs Julia ≥ 1.12. Its dependency
[PolySeries.jl](https://github.com/MSU-Beam-Dynamics/PolySeries.jl) is not
registered yet; the `[sources]` section of `Project.toml` fetches it from
GitHub.

```julia
using Pkg
Pkg.develop(path = "path/to/Konda")
Pkg.add(url = "https://github.com/MSU-Beam-Dynamics/TrackPad.jl")   # optional: lattices
Pkg.add("CairoMakie")                                               # optional: figures
```

## Quick start

```julia
using Konda

f  = henon_map(0.215)            # (x, p) ↦ R(2πν)(x, p - x²)
m  = TaylorMap(f, 2, 9)          # Taylor map of 2 variables to order 9
ka = koopman_analysis(m)

x = [0.2, 0.0]
tune(ka, 1, x)                   # amplitude-dependent tune at x
action(ka, 1, x)                 # approximate invariant |w|²/2

orb = orbit(f, x, 4096)          # compare with tracking
tune_naff(orb)                   # 0.213631332
tune(ka, 1, orb[1:64, :])        # 0.213631353 (average over 64 turns)
invariant_fluctuation(eigenfunction(ka, 1), orb)   # 1.6e-6: |w| is constant along the orbit
```

With TrackPad loaded, `TaylorMap(ring, beam; order = 5)` is the 4-D map of a
lattice about its closed orbit, and the same analyses apply. With Makie or
PlotlyJS loaded, `plot` draws the plot-ready results:

```julia
using CairoMakie
plot(amplitude_scan(ka, 0.01:0.01:0.45; map = f))   # tunes and invariant fluctuation against amplitude
plot(working_point_diagram(ka; max_order = 10))     # distance of the working point from the resonances
```

## What is in the package

| Topic | Main functions |
|---|---|
| [Maps and observables](https://msu-beam-dynamics.github.io/Konda.jl/dev/guide/maps/) | `TaylorMap`, `compose`, `inverse`, `PolyFunction`; Hénon, McMillan and other model maps |
| [Koopman eigenfunctions](https://msu-beam-dynamics.github.io/Konda.jl/dev/guide/koopman/) | `koopman_analysis`, `eigenfunction`, `tune`, `action`, `eigenfunction_map`, `convergence_metric` |
| [Subspaces, Jordan chains and invariants](https://msu-beam-dynamics.github.io/Konda.jl/dev/guide/subspaces/) | `koopman_subspace`, `jordan_form` (square-matrix method), `approximate_invariants` |
| [Normal forms and resonances](https://msu-beam-dynamics.github.io/Konda.jl/dev/guide/normalform/) | `normal_form`, `detuning`, `resonance_table`, `driving_terms` |
| [Invariant flows](https://msu-beam-dynamics.github.io/Konda.jl/dev/guide/flows/) | `invariant_flow_tunes`, `hamiltonian_flow` |
| [Invariant tori](https://msu-beam-dynamics.github.io/Konda.jl/dev/guide/tori/) | `InvariantTorus`, `invariant_torus`, `torus_error`, `transverse_growth` |
| [Tracking, NAFF and EDMD](https://msu-beam-dynamics.github.io/Konda.jl/dev/guide/tracking/) | `orbit`, `tune_naff`, `dynamic_aperture`, `lyapunov_exponent`, `edmd_matrix`, `fit_invariant` |
| [Lattices with TrackPad](https://msu-beam-dynamics.github.io/Konda.jl/dev/guide/lattices/) | `TaylorMap(ring, beam)`, `transverse_map`, `closed_orbit` |
| [Plotting](https://msu-beam-dynamics.github.io/Konda.jl/dev/guide/plotting/) | `amplitude_scan`, `phase_portrait`, `tune_diagram`, `working_point_diagram`, `action_angle`, `frequency_map`, `orbit_view`, `poincare_section` |

[The method](https://msu-beam-dynamics.github.io/Konda.jl/dev/theory/) explains
the construction and how the methods relate (square-matrix method, Koopman
eigenfunctions, normal forms, invariant flows, invariant tori, EDMD).
[Conventions and limitations](https://msu-beam-dynamics.github.io/Konda.jl/dev/conventions/)
covers coordinates, signs, validation and scope. Every exported name has a
docstring (`?koopman_analysis`).

## Examples and contributing

[`examples/`](examples/) holds runnable scripts: `henon.jl` goes through every
tool on the Hénon map, `plotting.jl` draws every figure (in the environment
`examples/Project.toml`), and `madx_lattice.jl` and `pals_lattice.jl` analyse a
lattice file. [`AGENTS.md`](AGENTS.md) lists the commands, layout, conventions
and pitfalls for contributors and AI coding agents. To build the documentation
locally, run `julia --project=docs docs/make.jl`.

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
