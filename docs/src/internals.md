# How the code is organised

This page is for readers of the source: contributors, and anyone who wants to
build a new method on the same objects.

## Layers

Each file in `src/` depends only on the files above it:

| File | Contents |
|:---|:---|
| `basis.jl` | [`MonomialBasis`](@ref): exponent table, degree blocks, the monomial tree; conversion to and from PolySeries `CTPS`; `_traverse`, the engine behind composition |
| `taylormap.jl` | [`PolyFunction`](@ref) and [`TaylorMap`](@ref); `compose`, `inverse`, `restrict`, `change_coordinates` |
| `linear.jl` | [`LinearNormalization`](@ref): eigenvectors of the symplectic one-turn matrix, mode numbers of monomials, resonance tests |
| `koopman.jl` | [`koopman_matrix`](@ref); the map in complex normal coordinates; the triangular elimination for an invariant subspace; [`koopman_analysis`](@ref) and its per-point functions; [`eigenfunction_map`](@ref) and its inverse [`from_eigenfunctions`](@ref) |
| `subspace.jl` | [`koopman_subspace`](@ref) for any eigenvalue; [`jordan_form`](@ref); [`approximate_invariants`](@ref) |
| `normalform.jl` | [`normal_form`](@ref), order by order |
| `resonance.jl` | [`resonance_table`](@ref), [`driving_terms`](@ref) |
| `frequency.jl` | [`orbit`](@ref), [`naff`](@ref), [`tune_naff`](@ref), [`tune_difference`](@ref), [`invariant_fluctuation`](@ref), [`survives`](@ref), [`dynamic_aperture`](@ref), [`lyapunov_exponent`](@ref) |
| `flow.jl` | Hamiltonian flows of invariants and [`invariant_flow_tunes`](@ref) |
| `convergence.jl` | [`convergence_metric`](@ref): the torus iteration in the eigenfunction angles |
| `torus.jl` | [`InvariantTorus`](@ref) and its constructors; [`invariant_torus`](@ref), the Gauss–Newton collocation solver; [`torus_error`](@ref), [`torus_deviation`](@ref), [`transverse_growth`](@ref) |
| `edmd.jl` | [`edmd_matrix`](@ref); [`fit_invariant`](@ref), the least-squares invariant |
| `models.jl` | model maps and their invariants |
| `plotdata.jl` | the plot-ready results, including [`frequency_map`](@ref), [`orbit_view`](@ref) and [`poincare_section`](@ref), and the colours, labels and shadings both plotting extensions share |

The extensions in `ext/` load when their trigger package is loaded:

| Extension | Trigger | Adds |
|:---|:---|:---|
| `KondaTrackPadExt` | TrackPad | `TaylorMap(lattice, beam)`, [`closed_orbit`](@ref), [`transverse_map`](@ref) |
| `KondaMakieExt` | Makie | `plot`, `plot(fig[i, j], x)`, `plot!(ax, x; panel)` for the five results |
| `KondaPlotlyBaseExt` | PlotlyBase | `Plot(x; layout...)` for the five results |

`closed_orbit` and `transverse_map` are declared in `src/Konda.jl` as empty
functions with docstrings, so that they can be exported; the TrackPad
extension adds their methods.

## Polynomials

A polynomial is a coefficient vector on a [`MonomialBasis`](@ref); a map is an
`nv × N` matrix of them, one row per output coordinate. The basis order is the
graded order of PolySeries, so a coefficient vector converts to a PolySeries
`CTPS` without re-indexing (`_to_ctps`, `_from_ctps`).

Composition is the operation everything rests on: the Koopman matrix, `compose`
and the conversion of eigenfunctions back to phase-space coordinates are all
compositions. Each monomial ``i`` is stored with a parent and a variable,
``\psi_i = \psi_{\mathrm{parent}(i)}\, z_{\mathrm{pvar}(i)}``, which makes the
monomials a tree. `_traverse(visit, basis, g, needed)` walks the tree depth
first and computes the image ``g^{\alpha}`` of each monomial with one
truncated `CTPS` multiplication from its parent's image, calling
`visit(i, image)` for each. `_needed` prunes the branches whose monomials carry
no coefficient. `koopman_matrix` visits every monomial and stores each image
as a row of ``K``; `_compose_coeffs(C, G, basis)` accumulates the images
weighted by the coefficients ``C``.

## The Koopman analysis, step by step

[`koopman_analysis`](@ref)`(m)` does the following:

1. `linear_normalization(m)` finds ``V`` with ``u = V^{-1}x``,
   ``u = (z_1, \bar z_1, \dots)``.
2. `_normal_coordinates_map` changes the map to the coordinates ``u`` and then
   overwrites its linear part with the exact diagonal
   ``\mathrm{diag}(\lambda_1, \bar\lambda_1, \dots)`` (and its constant part with
   zero, after checking it is small). This makes the Koopman matrix *exactly*
   upper triangular, which the elimination below relies on.
3. `koopman_matrix` gives ``K`` of that map.
4. For each degree of freedom ``j``, `_subspace_indices` selects the monomials
   whose diagonal entry ``K_{dd}`` equals ``\lambda_j`` within `tol`, plus those
   that differ from the mode numbers of ``z_j`` by a multiple of a listed
   resonance (`_mode_numbers`, `_on_resonance`).
5. `_invariant_subspace(K, D)` solves ``WK = BW`` with ``W_{:,D} = I`` by
   back-substitution, row by row from the last monomial of ``D``. Each entry of
   ``W`` outside ``D`` costs one division by ``K_{jj} - K_{dd}``; the smallest
   denominator is kept as `min_denominator`.
6. `_log_reduced(B, λ)` computes ``L = \log(B/\lambda)`` as a finite series
   when ``B/\lambda`` is unipotent.
7. The rows of ``W`` and of ``LW`` are converted from coefficients in ``u`` to
   polynomials of ``x`` by composing with the linear map ``u = V^{-1}x``
   (`_linear_coeffs`, `_compose_coeffs`), giving `mode.w` and `mode.p`.

`koopman_subspace` repeats steps 4–7 for any vector of mode numbers.
`jordan_form` decomposes ``L`` of a subspace into Jordan chains after balancing
the degrees (`_nilpotent_chains`). `normal_form` uses the same normal-coordinate
map and solves the homological equation degree by degree on the
transformation coefficients instead.

## Adding a method

A new method fits in as a function of a [`TaylorMap`](@ref) or a
[`KoopmanAnalysis`](@ref) that returns [`PolyFunction`](@ref)s or plain
numbers. Every diagnostic ([`orbit`](@ref), [`invariant_fluctuation`](@ref),
[`invariant_flow_tunes`](@ref), [`tune_naff`](@ref), [`phase_portrait`](@ref))
accepts such functions, so the method can be compared with the others at
once. Then:

1. export it from `src/Konda.jl` and give it a docstring with an `# Examples`
   section;
2. test it against tracking or an exact result in `test/runtests.jl`, with
   deterministic inputs;
3. add it to the [API reference](@ref) and to the guide page it belongs to.
   The documentation build fails when an exported, documented name is missing
   from the pages. A main entry point also goes in the diagram on the home
   page, `docs/src/assets/overview.svg`, which is written by hand.

## Tests and documentation

- `julia --project -e 'using Pkg; Pkg.test()'` runs `test/runtests.jl`
  (about four minutes). It includes `test/plotting.jl`, which builds the plot
  data and, through `test/makie.jl` and `test/plotly.jl`, renders it with
  both extensions, and `test/trackpad.jl` when TrackPad can be loaded.
- `julia --project=docs docs/make.jl` builds this site into `docs/build`
  and runs every `@example` block on the pages.
- The docstrings carry `# Examples` sections whose outputs were checked
  against the code; Documenter does not run them (they are `julia-repl`, not
  `jldoctest`, blocks), so update them by hand when a result changes.
