"""
    Konda

**K**oopman **O**perator for **N**onlinear **D**ynamics in **A**ccelerators.

Konda analyses a nonlinear one-turn map about a fixed point through its Koopman
operator, the linear operator `(U f)(z) = f(M(z))` acting on observables. The
map is a truncated Taylor map (built from any Julia function with PolySeries,
or from a TrackPad lattice), and the Koopman operator is represented on the
monomial basis. From it the package derives

- Koopman (generalised) eigenfunctions: approximate action-angle variables,
- amplitude-dependent tunes and approximate invariants,
- nonlinear normal forms and detuning coefficients,
- resonance tables and driving terms,
- frequencies from known or approximate invariants (invariant-flow method),
- the convergence map: invariant tori iterated in the eigenfunction angles,
- single invariant tori as Fourier series, solved by Gauss–Newton collocation,
  with their invariance error, deviation from tracking and transverse stability,
- reference tools: tracking, survival and dynamic aperture, NAFF and tune
  differences modulo 1, finite-time Lyapunov exponents, and a data-driven
  (EDMD) Koopman matrix and least-squares fitted invariants,
- plot-ready results (amplitude scans, phase portraits, tune diagrams,
  working-point diagrams, action-angle plots, frequency maps, orbits in three
  dimensions, Poincaré sections) that `plot` draws with Makie or
  PlotlyBase/PlotlyJS.

Documentation: https://msu-beam-dynamics.github.io/Konda.jl/dev/
"""
module Konda

using LinearAlgebra
using StaticArrays
import PolySeries
import ForwardDiff

export MonomialBasis, monomials, monomial_index, exponents
export PolyFunction, TaylorMap, nvars, order, linear_part, constant_part,
       compose, inverse, restrict, change_coordinates
export LinearNormalization, linear_normalization, linear_tunes, to_normal, from_normal
export KoopmanAnalysis, KoopmanMode, koopman_matrix, koopman_analysis,
       eigenfunction, phase_advance, tune, tunes, action, actions, invariant,
       chain_function, koopman_residual, KoopmanSubspace, koopman_subspace, JordanForm, jordan_form,
       approximate_invariants, approximate_invariant,
       EigenfunctionMap, eigenfunction_map, from_eigenfunctions
export NormalForm, normal_form, normal_coordinates, detuning
export resonance_table, driving_terms
export orbit, naff, tune_naff, tune_difference, invariant_fluctuation, survives, dynamic_aperture,
       lyapunov_exponent
export convergence_metric
export InvariantTorus, invariant_torus, torus_error, torus_deviation, transverse_growth
export hamiltonian_flow, symplectic_gradient, invariant_flow_tunes
export edmd_matrix, fit_invariant
export henon_map, henon_map_4d, mcmillan_map, mcmillan_invariant,
       mcmillan_map_4d, mcmillan_invariants_4d, cubic_map, sextupole_octupole_map
export AmplitudeScan, amplitude_scan, PhasePortrait, phase_portrait,
       TuneDiagram, tune_diagram, WorkingPointDiagram, working_point_diagram,
       ActionAngle, action_angle, FrequencyMap, frequency_map, OrbitView, orbit_view,
       PoincareSection, poincare_section

include("basis.jl")
include("taylormap.jl")
include("linear.jl")
include("koopman.jl")
include("subspace.jl")
include("normalform.jl")
include("resonance.jl")
include("frequency.jl")
include("flow.jl")
include("convergence.jl")
include("torus.jl")
include("edmd.jl")
include("models.jl")
include("plotdata.jl")      # plot-ready results; rendered by the Makie and PlotlyBase extensions

# Implemented by the TrackPad extension (ext/KondaTrackPadExt.jl).
"""
    closed_orbit(lattice, beam; dp=0.0)

Closed orbit of a TrackPad lattice. Available after `using TrackPad`.
"""
function closed_orbit end

"""
    transverse_map(lattice, beam; dp=0.0)

One-turn tracking function of a TrackPad lattice on 4-D deviations from the
closed orbit. Available after `using TrackPad`.
"""
function transverse_map end
export closed_orbit, transverse_map

end # module
