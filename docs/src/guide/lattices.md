# Lattices with TrackPad

With [TrackPad.jl](https://github.com/MSU-Beam-Dynamics/TrackPad.jl) loaded,
Konda builds the one-turn map of a periodic lattice and analyses it like any
other map. TrackPad is a weak dependency: add it to the environment, by URL
until it is registered.

```julia
using Pkg
Pkg.add(url = "https://github.com/MSU-Beam-Dynamics/TrackPad.jl")
```

## From a lattice to a Koopman analysis

TrackPad reads MAD-X files (`read_madx`) and PALS files, the YAML-based
Particle Accelerator Lattice Standard (`read_pals`). This example uses the FODO
cell with sextupoles in
[`examples/data/fodo.pals.yaml`](https://github.com/MSU-Beam-Dynamics/Konda.jl/blob/main/examples/data/fodo.pals.yaml):

```@example lattice
using Konda, TrackPad

file = joinpath(pkgdir(Konda), "examples", "data", "fodo.pals.yaml")
ring, beam = read_pals(file)
isperiodic(ring) || (ring = Lattice(ring.elements; name = ring.name, periodic = true))
nothing # hide
```

A one-turn map needs a ring: `periodic: true` on the PALS `BeamLine` makes
one, and `read_madx(file; periodic = true)` does the same for MAD-X; the last
line closes a line that was read without it.

`TaylorMap(ring, beam; order)` computes the 4-D transverse map
``(x, p_x, y, p_y)`` with TrackPad's TPSA, about the closed orbit and in
deviations from it, at a fixed momentum offset `dp`:

```@example lattice
m = TaylorMap(ring, beam; order = 5)
ka = koopman_analysis(m)
```

```@example lattice
nf = normal_form(m)
detuning(nf)                              # ∂νⱼ/∂Jₖ in 1/m
```

## Comparing with tracking

[`transverse_map`](@ref) is the exact, tracked one-turn map on the same
deviations, the function whose Taylor expansion `TaylorMap(ring, beam)` is. Use
it to check the analysis:

```@example lattice
M = transverse_map(ring, beam)
x0 = [1e-3, 0.0, 5e-4, 0.0]
orb = Konda.orbit(M, x0, 2048)
[tune_naff(orb, ka.normalization, j) for j in 1:2], tunes(ka, orb[1:64, :])
```

TrackPad exports its own `orbit`, so with both packages loaded write
`Konda.orbit`. Pass `ka.normalization` to [`tune_naff`](@ref): in a lattice
``x - ip_x`` is not a pure rotation, while the linear normal coordinate is.

## Off-momentum maps and chromaticity

`dp` sets the relative momentum offset ``(P - P_0)/P_0`` of both the map and
the closed orbit. A chromatic tune shift follows from two analyses:

```@example lattice
dp = 1e-4
ν0 = linear_tunes(ka)
νp = linear_tunes(koopman_analysis(TaylorMap(ring, beam; order = 2, dp)))
(νp - ν0) / dp                            # dν/dδ
```

`closed_orbit(ring, beam; dp)` returns the 6-D expansion point; phase-space
points passed to the analysis are deviations from its first four coordinates.

## Notes

- The map is 4-D transverse at fixed momentum: the longitudinal coordinate is
  dropped and the lattice should have no active RF cavity. Synchrotron motion
  is not handled yet.
- Amplitudes are in the units of the lattice coordinates (metres and
  radians), so `actions` and `detuning` are in metres and 1/m.
- For an amplitude scan of a lattice, pass `map = transverse_map(ring, beam)`
  to [`amplitude_scan`](@ref) and give the direction a small component in the
  other plane, as described in [Plotting](@ref).
