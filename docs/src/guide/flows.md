# Invariant flows

[`invariant_flow_tunes`](@ref) computes the tunes of an orbit from its
invariants, without expanding the angle and without long tracking (see
[Frequencies from invariant flows](@ref) in *The method* for the idea). Each
invariant generates a Hamiltonian flow along the torus. The method finds the
flow times that reproduce one turn of the map and those that close a loop on
the torus, and returns ``\boldsymbol\nu = T^{-1}\boldsymbol\tau``.

## Exact invariants

The McMillan map is integrable, with a known invariant, so the method is exact
up to the integration tolerance:

```@example flows
using Konda
a, b = 1.6, 1.0
f = mcmillan_map(a, b)
K = mcmillan_invariant(a, b)
z0 = [0.5, 0.2]
r = invariant_flow_tunes(f, K, z0)
```

`r.tunes` are the frequencies, `r.tau` and `r.T` the one-turn and loop times,
and `r.residuals` the phase-space mismatch of each solution. Tracking agrees:

```@example flows
tune_naff(orbit(f, z0, 4096))
```

For two degrees of freedom pass a tuple of two invariants in involution; see
[Choosing the loops](@ref) for an example.

## Approximate invariants

For a non-integrable map, any approximate invariant works: the Koopman action
[`invariant`](@ref)`(ka, j)`, the eigenvalue-1 polynomial
[`approximate_invariant`](@ref)`(ka, j)`, or any differentiable function of the
phase-space point. The flows of approximate invariants do not commute or close
exactly, and `residuals` measures by how much. The tune is then as good as the
invariant: at ``x_0 = (0.2, 0)`` the flow of ``|w|^2/2`` from an order-9 map
gives the tracked tune to about ``10^{-6}``.

```@example flows
g = henon_map(0.215)
ka = koopman_analysis(TaylorMap(g, 2, 9))
x0 = [0.2, 0.0]
invariant_flow_tunes(g, invariant(ka, 1), x0).tunes, tune_naff(orbit(g, x0, 4096))
```

## Scans

Beyond the region where an approximate invariant is accurate, its flows can
run away, take a long time, or close on the wrong loops. The method then
returns `NaN` in every field, and three limits decide how soon it gives up:
a flow is lost when a coordinate exceeds `bound` in absolute value, when a
flow time exceeds `maxtime`, or when an integration needs more than `maxsteps`
steps. For a scan over many starting points, set all three; `rtol = 1e-9` is
enough for approximate invariants:

```@example flows
limits = (rtol=1e-9, maxsteps=5000, bound=1, maxtime=20)
[invariant_flow_tunes(g, invariant(ka, 1), [x, 0.0]; limits...).tunes[1] for x in (0.2, 0.4, 0.6)]
```

## The flow itself

[`hamiltonian_flow`](@ref) transports a point along the flow of an invariant
for a time ``t`` (adaptive Dormand–Prince integration):

```@example flows
Kw = invariant(ka, 1)
r1 = invariant_flow_tunes(g, Kw, x0)
hamiltonian_flow(Kw, x0, only(r1.tau)) - g(x0)     # flowing for τ ≈ one turn of the map
```

[`symplectic_gradient`](@ref) gives the vector field
``(\dot x_k, \dot p_k) = (\partial K/\partial p_k, -\partial K/\partial x_k)``.
It takes the point as a static vector (`SVector` from StaticArrays):

```@example flows
using StaticArrays
symplectic_gradient(Kw, SVector{2}(x0))
```

## Choosing the loops

Which closed loops are found, and therefore the basis in which the
frequencies are expressed, is set by `phases`: a function ``z \mapsto
(c_1, \dots, c_n)`` of complex numbers whose arguments are the torus angles.
The default ``c_k = x_k - ip_k`` suits orbits that encircle the origin in every
plane and gives tunes with the package's sign convention, in
``(-1/2, 1/2]``. For other orbits, pass angles that do wind around the torus, or give
starting guesses for the loop times `T0` (an ``n \times n`` matrix whose
columns are loops) and `tau0` instead.

The 4-D McMillan map is integrable with two invariants in involution, the
second being the angular momentum. Its orbits oscillate radially while they
turn about the axis, so the natural angles are those of the radial oscillation
and of the rotation (the benchmark of arXiv:2512.16060, Eq. (27)):

```@example flows
F = mcmillan_map_4d(1.6, 1.0)
K1, K2 = mcmillan_invariants_4d(1.6, 1.0)
z4 = [3.0, 0.5, 1.0, 0.5]
radius(z) = hypot(z[1], z[3])
rs = [radius(z) for z in eachrow(orbit(F, z4, 2000))]
rc = (maximum(rs) + minimum(rs)) / 2                  # centre of the radial oscillation
phases(z) = (complex(radius(z) - rc, -(z[1] * z[2] + z[3] * z[4]) / radius(z)),
             complex(z[1], z[3]))
r4 = invariant_flow_tunes(F, (K1, K2), z4; phases)
r4.tunes, maximum(r4.residuals)
```
