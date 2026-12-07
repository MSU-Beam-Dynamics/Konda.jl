# Maps and observables

Every analysis in Konda starts from a [`TaylorMap`](@ref), a one-turn map
truncated at a total degree, and produces [`PolyFunction`](@ref)s, polynomial
functions of phase space. Both are stored as coefficients on a
[`MonomialBasis`](@ref).

## The monomial basis

`MonomialBasis(nv, order)` holds the monomials in `nv` variables up to total
degree `order`, in the graded order of PolySeries: the constant, the
variables, the degree-2 monomials, and so on.

```@example maps
using Konda
b = MonomialBasis(2, 3)
```

```@example maps
[exponents(b, i) for i in 1:b.N]      # exponents of x and p, monomial by monomial
```

```@example maps
monomials(b, [0.5, 2.0])              # the values of all monomials at (x, p) = (0.5, 2)
```

Bases are cached: two calls with the same arguments return the same object,
and the operations on polynomials require their operands to share it.

## Taylor maps from a function

`TaylorMap(f, nv, order)` expands a Julia function by evaluating it on
truncated power series (PolySeries `CTPS` numbers). The function must
therefore be generic: it takes a vector and returns a vector, uses arithmetic,
powers and the elementary functions PolySeries implements (`sqrt`, `exp`,
`log`, `sin`, `cos`, …), and does not convert its arguments to `Float64` or
write them into a preallocated `Float64` array.

```@example maps
kick_rotate(z) = [cos(0.3) * z[1] + sin(0.3) * (z[2] - z[1]^2),
                  -sin(0.3) * z[1] + cos(0.3) * (z[2] - z[1]^2)]
m = TaylorMap(kick_rotate, 2, 5)
```

The map is called like a function, and gives the truncated polynomial:

```@example maps
m([0.1, 0.0]) - kick_rotate([0.1, 0.0])
```

### Expanding about a fixed point that is not the origin

The Koopman analysis needs the fixed point at the origin. When it is
elsewhere, pass it as `center`: the map is then stored in deviations from it,
``\delta \mapsto f(c + \delta) - c``.

```@example maps
g(z) = [z[1] + z[2]^2 - 4, z[2]]          # fixed point at (0, 2)
mc = TaylorMap(g, 2, 3; center = [0.0, 2.0])
constant_part(mc)                         # zero: the centre is a fixed point
```

`constant_part` should vanish for a map about a fixed point;
[`koopman_analysis`](@ref) and [`normal_form`](@ref) throw an error when it
does not.

### Other constructors

- `TaylorMap(polys)` wraps a vector of PolySeries polynomials.
- `TaylorMap(basis, c)` wraps an `nv × N` coefficient matrix; row `k` is the
  polynomial of output coordinate `k`.
- `TaylorMap(lattice, beam; order)` computes the map of a TrackPad lattice
  about its closed orbit; see [Lattices with TrackPad](@ref).

## Working with maps

| Function | Result |
|:---|:---|
| `nvars(m)`, `order(m)` | number of variables, truncation order |
| `linear_part(m)`, `constant_part(m)` | the Jacobian and the image of the expansion point |
| `compose(f, g)` | the truncated composition ``f \circ g``, for two maps or an observable and a map |
| `inverse(m)` | the truncated inverse (zero constant part, invertible linear part) |
| `restrict(m, keep; order)` | the map on a subset of the variables, the others set to zero; may lower the order |
| `change_coordinates(m, V)` | the map in coordinates ``u`` with ``z = Vu`` |

```@example maps
m2 = compose(m, m)                        # two turns
m2([0.1, 0.0]) ≈ kick_rotate(kick_rotate([0.1, 0.0]))
```

```@example maps
mi = inverse(m)
compose(mi, m)([0.05, 0.02])              # the identity, to truncation order
```

`restrict` reduces, for example, a 6-D map at fixed momentum to its 4-D
transverse part, or a 4-D map to one plane:

```@example maps
m4 = TaylorMap(henon_map_4d(0.21, 0.31), 4, 3)
restrict(m4, 1:2)                         # the horizontal plane with y = py = 0
```

## Observables

A [`PolyFunction`](@ref) is a scalar polynomial ``f(z) = \sum_i c_i \psi_i(z)``
on a basis. It is what the analyses return: eigenfunctions, invariants,
subspace functions. It can be evaluated at real or complex points and at
ForwardDiff dual numbers, so it can be differentiated.

```@example maps
J = PolyFunction(b, [0, 0, 0, 0.5, 0, 0.5, 0, 0, 0, 0])   # (x² + p²)/2 on the order-3 basis
J([0.3, 0.4])
```

They support `+`, `-`, multiplication by a number, `conj`, and the product
`f * g`, truncated at the basis order. `compose(f, m)` applies the Koopman
operator of `m` to `f`, again truncated at the order: here ``J`` has degree 2
and the map degree 2, so the order-4 basis holds ``J \circ M`` exactly.

```@example maps
mq = TaylorMap(kick_rotate, 2, 4)
c = zeros(mq.basis.N)
c[monomial_index(mq.basis, [2, 0])] = 0.5
c[monomial_index(mq.basis, [0, 2])] = 0.5
J4 = PolyFunction(mq.basis, c)           # (x² + p²)/2 on the order-4 basis
UJ = compose(J4, mq)                     # the observable J ∘ M
UJ([0.1, 0.0]) ≈ J4(mq([0.1, 0.0]))
```

Any function that accepts a phase-space vector works where Konda expects an
observable ([`orbit`](@ref), [`invariant_fluctuation`](@ref),
[`invariant_flow_tunes`](@ref), [`phase_portrait`](@ref)); `PolyFunction` is the
form the analyses produce.
