# API reference

Every exported name, grouped as in the guide. In the REPL, `?name` shows the
same text.

```@meta
CurrentModule = Konda
```

```@docs
Konda
```

## Monomials and polynomials

```@docs
MonomialBasis
monomials
monomial_index
exponents
PolyFunction
```

## Taylor maps

```@docs
TaylorMap
nvars
order
linear_part
constant_part
compose
inverse
restrict
change_coordinates
```

## Linear normalisation

```@docs
LinearNormalization
linear_normalization
linear_tunes
to_normal
from_normal
```

## Koopman analysis

```@docs
koopman_matrix
koopman_analysis
KoopmanAnalysis
KoopmanMode
eigenfunction
eigenfunction_map
EigenfunctionMap
from_eigenfunctions
action
actions
tune
tunes
phase_advance
invariant
chain_function
koopman_residual
```

## Koopman subspaces

```@docs
koopman_subspace
KoopmanSubspace
jordan_form
JordanForm
approximate_invariants
approximate_invariant
```

## Normal forms

```@docs
normal_form
NormalForm
normal_coordinates
detuning
```

## Resonances

```@docs
resonance_table
driving_terms
```

## Tracking and frequency analysis

```@docs
orbit
naff
tune_naff
tune_difference
invariant_fluctuation
survives
dynamic_aperture
lyapunov_exponent
edmd_matrix
fit_invariant
```

## Invariant flows

```@docs
invariant_flow_tunes
hamiltonian_flow
symplectic_gradient
```

## Convergence map

```@docs
convergence_metric
```

## Invariant tori

```@docs
InvariantTorus
invariant_torus
torus_error
torus_deviation
transverse_growth
```

## Models

```@docs
henon_map
henon_map_4d
sextupole_octupole_map
cubic_map
mcmillan_map
mcmillan_invariant
mcmillan_map_4d
mcmillan_invariants_4d
```

## Plot-ready results

```@docs
amplitude_scan
AmplitudeScan
phase_portrait
PhasePortrait
tune_diagram
TuneDiagram
working_point_diagram
WorkingPointDiagram
action_angle
ActionAngle
frequency_map
FrequencyMap
orbit_view
OrbitView
poincare_section
PoincareSection
```

## Lattices (TrackPad extension)

These methods exist after `using TrackPad`.

```@docs
closed_orbit
transverse_map
```

## Figures (Makie and PlotlyBase extensions)

These methods exist after loading a Makie backend or PlotlyBase.

```@autodocs
Modules = [Base.get_extension(Konda, :KondaMakieExt), Base.get_extension(Konda, :KondaPlotlyBaseExt)]
```
