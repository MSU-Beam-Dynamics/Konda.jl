# Tutorial: the Hénon map

This page runs every main tool of Konda on one map and checks each result
against tracking. It follows [`examples/henon.jl`](https://github.com/MSU-Beam-Dynamics/Konda.jl/blob/main/examples/henon.jl),
which prints the same comparisons in more detail. All code on this page runs
when the documentation is built.

```@setup tutorial
using CairoMakie
CairoMakie.activate!(type = "png", px_per_unit = 1.5)
```

## The map

The Hénon map is a thin sextupole kick followed by a rotation by the phase
advance ``2\pi\nu``:

```math
\begin{pmatrix} x \\ p \end{pmatrix} \mapsto
R(2\pi\nu) \begin{pmatrix} x \\ p - x^2 \end{pmatrix}, \qquad
R(\mu) = \begin{pmatrix} \cos\mu & \sin\mu \\ -\sin\mu & \cos\mu \end{pmatrix}.
```

It is a plain Julia function of a vector. [`TaylorMap`](@ref) expands it about
the origin, which is its fixed point, to a given total degree:

```@example tutorial
using Konda, Printf

ν = 0.215
f = henon_map(ν)
m = TaylorMap(f, 2, 9)            # 2 variables, terms up to degree 9
```

The Taylor map is called like the function it approximates. Near the origin
the two agree to rounding, and the linear part is the one-turn matrix:

```@example tutorial
x0 = [0.2, 0.0]
m(x0) - f(x0)
```

```@example tutorial
linear_part(m)
```

Tracked orbits show what the analysis has to describe: closed curves around
the origin that deform with amplitude, and five islands of the ``5\nu = 1``
resonance further out.

```@example tutorial
amplitudes = 0.05:0.05:0.45
orbits = [orbit(f, [a, 0.0], 1000) for a in amplitudes]   # rows are turns
islands = [orbit(f, [a, 0.0], 1000) for a in (0.48, 0.55)]
fig = Figure(size = (520, 480))
ax = Axis(fig[1, 1]; xlabel = "x", ylabel = "p", aspect = DataAspect(),
          title = "Hénon map, ν = 0.215: 1000 turns per orbit")
for orb in [orbits; islands]
    scatter!(ax, orb[:, 1], orb[:, 2]; markersize = 2, color = :black)
end
fig
```

## The Koopman eigenfunction

[`koopman_analysis`](@ref) builds the Koopman matrix of the map on the 55
monomials of degree ≤ 9 and finds, for each degree of freedom, the polynomial
``w`` that the map multiplies by a phase. To lowest order ``w`` is the complex
linear normal coordinate ``z = \hat x - i\hat p``.

```@example tutorial
ka = koopman_analysis(m)
```

```@example tutorial
ka.modes[1]
```

`min denominator` is the closest the construction came to dividing by zero; a
small value would signal a nearby resonance (see
[Normal forms and resonances](@ref)). The algebraic residual of the
construction is at rounding level:

```@example tutorial
koopman_residual(ka, 1)
```

The eigenfunction ``w \approx \sqrt{2J}\,e^{i\theta}`` is a complex polynomial of
``(x, p)``. Over one turn it is multiplied by
``e^{2\pi i\nu + i\varphi(x)}``, where the phase advance ``\varphi`` depends on
the amplitude: its real part is ``2\pi`` times the tune shift, its imaginary
part how far ``|w|`` is from invariant.

```@example tutorial
w = eigenfunction(ka, 1)
φ = phase_advance(ka, 1, x0)
```

So the tune at ``x_0`` follows from the start point alone, and it matches the
rotation of ``w`` over one tracked turn:

```@example tutorial
tune(ka, 1, x0), angle(w(f(x0)) / w(x0)) / 2π
```

## Tunes against amplitude

Five methods give the tune of the orbit through ``(a, 0)``:

- **NAFF** on 4096 tracked turns, the reference;
- **Koopman** from the start point alone, [`tune`](@ref)`(ka, 1, x)`;
- **Koopman** averaged over the first 64 turns of the orbit, which removes most
  of the residual dependence on the angle;
- the classical **normal form**, [`normal_form`](@ref), averaged in the same way;
- the **invariant flow** of ``|w|^2/2``, [`invariant_flow_tunes`](@ref), which
  needs one turn of the map and no tracking.

```@example tutorial
nf = normal_form(m)
K = invariant(ka, 1)                   # x ↦ |w(x)|²/2
println("  a     NAFF 4096     Koopman   Koopman 64  normal f. 64  inv. flow   (difference from NAFF)")
for a in (0.05, 0.1, 0.2, 0.3, 0.4)
    x = [a, 0.0]
    orb = orbit(f, x, 4096)
    νn = tune_naff(orb)
    @printf("  %.2f  %.9f  %+.1e  %+.1e   %+.1e     %+.1e\n", a, νn,
            tune(ka, 1, x) - νn, tune(ka, 1, orb[1:64, :]) - νn,
            tunes(nf, orb[1:64, :])[1] - νn, invariant_flow_tunes(f, K, x).tunes[1] - νn)
end
```

The tune falls by about 0.006 over this range. The Koopman and normal-form
tunes follow it to ``10^{-8}`` at ``a = 0.2`` and to ``10^{-6}`` at
``a = 0.3``; averaging over 64 turns gains a factor of 2 to 4. The two solve the
same equations (see [The method](@ref)), so their errors are of the same size.
The invariant flow is less accurate at large amplitude, because it relies on
``|w|^2/2`` being invariant along the whole torus, but it needs no tracking at
all.

[`amplitude_scan`](@ref) does this comparison on a line of starting points and
returns a result that `plot` draws. The lower panel shows the relative
fluctuation of each action along the tracked orbit:

```@example tutorial
scan = amplitude_scan(ka, 0.01:0.01:0.45; map = f, normal_form = nf)
plot(scan; figure = (size = (650, 560),))
```

## How invariant is the action?

[`invariant_fluctuation`](@ref) measures ``\mathrm{std}(|f|)/\mathrm{mean}(|f|)``
along an orbit; it vanishes for an exact invariant. The linear action
``|z|^2/2`` varies by 2 to 11 percent along these orbits, the nonlinear actions
by orders of magnitude less:

```@example tutorial
linear_action(x) = abs2(only(to_normal(ka.normalization, x))) / 2
println("  a     linear |z|²/2  Koopman |w|²/2  normal form |ζ|²/2")
for a in (0.05, 0.1, 0.2, 0.3)
    orb = orbit(f, [a, 0.0], 4096)
    @printf("  %.2f  %.1e        %.1e         %.1e\n", a, invariant_fluctuation(linear_action, orb),
            invariant_fluctuation(K, orb), invariant_fluctuation(x -> actions(nf, x)[1], orb))
end
```

The contours of ``|w|^2/2`` through the starting points lie on the tracked
orbits ([`phase_portrait`](@ref)). On the left each orbit shows as a dark line
under its contour; on the right the same contours are drawn over the angle
``\arg w`` of the eigenfunction:

```@example tutorial
fig = Figure(size = (1000, 460))
plot(fig[1, 1], phase_portrait(ka, orbits[1:6]))
plot(fig[1, 2], phase_portrait(ka, orbits[1:6]; angle = true))
fig
```

Along a single orbit, [`action_angle`](@ref) shows the action against its
angle. For an exact invariant the line would be flat. What remains, at the
level of ``5 \times 10^{-6}``, has a five-fold pattern, the signature of the
nearby ``5\nu = 1`` resonance:

```@example tutorial
plot(action_angle(ka, orbit(f, x0, 500); normal_form = nf, linear = false))
```

## Convergence with the order

Raising the truncation order improves the eigenfunction until the series
reaches its radius of convergence, set by the nearest resonance. On the orbit
through ``x_0 = (0.2, 0)``:

```@example tutorial
ref = orbit(f, x0, 4096)
νref = tune_naff(ref)
println("  order  monomials  |ν - ν_NAFF|  fluctuation of |w|²/2")
for n in 3:2:11
    k = koopman_analysis(TaylorMap(f, 2, n))
    @printf("  %5d  %9d  %.1e       %.1e\n", n, size(k.K, 1),
            abs(tune(k, 1, ref[1:64, :]) - νref), invariant_fluctuation(invariant(k, 1), ref))
end
```

## The same matrix, other methods

The Koopman matrix holds more than one eigenfunction. Its subspace for the
eigenvalue 1 gives polynomial invariants, and the Jordan form of the subspace
for ``e^{2\pi i\nu}`` is L. H. Yu's square-matrix method
([Subspaces, Jordan chains and invariants](@ref)):

```@example tutorial
I1 = approximate_invariant(ka, 1)      # eigenvalue 1, led by the linear action
jf = jordan_form(ka, 1)                # square-matrix method
w0, w1 = jf.functions[1], jf.functions[2]
(invariant_fluctuation(I1, ref), -im * w1(x0) / w0(x0) ≈ φ)
```

The phase advance ``-i w_1/w_0`` of the square-matrix method is the Koopman
phase advance ``\varphi``. The eigenvalue-1 invariant fluctuates more than
``|w|^2/2`` from the same map: it is one order less accurate (see
[The method](@ref)).

## Where the expansion stops

The nearest low-order resonance of ``\nu = 0.215`` is ``5\nu = 1``
([`resonance_table`](@ref)):

```@example tutorial
resonance_table(ka; max_order = 6, nmax = 3)
```

[`driving_terms`](@ref) ranks the terms of the eigenfunction by size at a
given amplitude, with the resonance each drives and its denominator. At
``|z| = 0.3`` the largest are the low-order terms of the sextupole kick, all
far from their resonances (denominators above 1):

```@example tutorial
driving_terms(ka, 1; amplitude = 0.3, nmax = 3)
```

Beyond ``a \approx 0.47`` the starting points lie in the island chain of the
first figure, in its chaotic layer or inside the islands, and the tracked tune
locks to ``1/5``. A non-resonant
eigenfunction cannot describe islands: the normal-form tune leaves the tracked
one, the Koopman tune stays near it only by chance, and the fluctuation of
both nonlinear actions rises to that of the linear action. The particle
started at ``a = 0.5`` is lost (the gap in the lower panel):

```@example tutorial
wide = amplitude_scan(ka, 0.02:0.02:0.6; map = f, normal_form = nf)
plot(wide; figure = (size = (650, 560),))
```

To go further, see [Normal forms and resonances](@ref) for keeping a resonance
in the analysis, and [Conventions and limitations](@ref) for what the
perturbative method can and cannot describe.
