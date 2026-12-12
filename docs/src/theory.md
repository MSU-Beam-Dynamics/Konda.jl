# The method

This page explains what Konda computes and why the pieces fit together. It
assumes familiarity with one-turn maps, tunes and actions, but not with Koopman
operators. Notation: the map ``M`` acts on ``2d`` phase-space variables
(``d`` degrees of freedom) ordered ``(x_1, p_1, \dots, x_d, p_d)``, it is
truncated at total degree ``n``, and its fixed point is at the origin.

## The Koopman operator

A one-turn map ``M`` moves particles. Its Koopman operator ``U`` moves
*observables*, functions ``f`` of phase space:

```math
(U f)(z) = f(M(z)).
```

``U`` is linear, ``U(af + bg) = a\,Uf + b\,Ug``, however nonlinear ``M`` is.
The price is that it acts on an infinite-dimensional space of functions. The
reward is that linear algebra applies: an *eigenfunction* with
``f \circ M = \lambda f`` is a function that the map multiplies by a constant.

For a linear rotation by ``\mu = 2\pi\nu`` the complex coordinate
``z = x - ip`` is such an eigenfunction, with ``\lambda = e^{i\mu}``, and
``|z|^2/2`` is an invariant (eigenvalue 1). For a nonlinear map the ideal
counterpart is the action-angle variable ``w = \sqrt{2J}\,e^{i\theta}``, whose
angle advances by ``2\pi\nu(J)`` per turn:

```math
w \circ M = e^{2\pi i\,\nu(J)}\, w .
```

The "eigenvalue" now depends on the action. Konda finds polynomial
approximations of ``w``, and the structure of the Koopman operator explains
how an amplitude-dependent eigenvalue appears in linear algebra.

## The Koopman matrix

Expand observables on the monomials ``\psi_i = z^{\alpha^{(i)}}`` of degree
``\le n`` (``N = \binom{2d+n}{2d}`` of them, in graded order: the constant,
the variables, then the degree-2 monomials, …). The Koopman matrix ``K``
records the image of each monomial:

```math
(\psi_i \circ M)(z) = \sum_j K_{ij}\, \psi_j(z) \pmod{\text{degree} > n}.
```

An observable ``f = \sum_i c_i \psi_i`` with coefficient row ``c`` is advanced
by ``c \mapsto cK``, so eigenfunctions are *left* eigenvectors of ``K``
([`koopman_matrix`](@ref)).

Because ``M(0) = 0``, the image of a monomial of degree ``k`` contains no
monomial of lower degree, and ``K`` is block upper triangular in the degree.
Dropping the terms above degree ``n`` is then exact as a quotient: the
truncated matrices compose like the maps, ``K(M \circ M) = K(M)\,K(M)``.

### Normal coordinates

Konda works in the complex normal coordinates of the linear part
([`linear_normalization`](@ref)):

```math
u = V^{-1} x, \qquad u = (z_1, \bar z_1, \dots, z_d, \bar z_d),
\qquad |z_j|^2 = 2J_j ,
```

in which the linear map multiplies ``z_j`` by ``\lambda_j = e^{2\pi i\nu_j}``
and ``\bar z_j`` by ``\bar\lambda_j``. A monomial
``u^\alpha = \prod_j z_j^{a_j}\,\bar z_j^{b_j}`` is then multiplied by
``\lambda^\alpha = \prod_j \lambda_j^{a_j - b_j}`` at linear order, so ``K`` is
upper triangular with ``\lambda^\alpha`` on its diagonal. The integers
``n_j = a_j - b_j`` are the monomial's *mode numbers*: it rotates with
``\mathbf{n} \cdot \boldsymbol{\nu}``.

## Degeneracy and the invariant subspace

The eigenvalue ``\lambda_j`` of ``z_j`` is shared by every monomial with the
same mode numbers,

```math
z_j\, |z_1|^{2a_1} |z_2|^{2a_2} \cdots , \qquad
\lambda^\alpha = \lambda_j ,
```

so it is highly degenerate, and an eigenvalue problem for ``\lambda_j`` alone
is ill-posed. Konda instead builds the whole *left invariant subspace*
attached to these monomials. With ``D`` the set of monomials whose eigenvalue
is ``\lambda_j``, it finds a matrix ``W`` with one row per element of ``D`` and

```math
W K = B W, \qquad W_{:,D} = I ,
```

where ``B`` is upper triangular. Every other column of ``W`` is fixed by one
division by ``K_{kk} - \lambda_j = \lambda^{\alpha^{(k)}} - \lambda_j``: this
is the homological equation of normal-form theory, and the smallest of these
denominators is reported as `min_denominator`. Away from resonances they are
all of order one.

Read as functions, the rows of ``W`` are polynomials
``\mathbf{w} = W \boldsymbol{\psi}`` that the map transforms linearly among
themselves:

```math
\mathbf{w} \circ M = B\, \mathbf{w}.
```

### Phase advance and tune

All diagonal entries of ``B`` equal ``\lambda_j``, so
``B = \lambda_j \exp(L)`` with ``L = \log(B/\lambda_j)`` strictly upper
triangular (nilpotent; the logarithm is a finite series). The function whose
linear part is ``z_j``, called ``w_j``, is the **Koopman eigenfunction**
([`eigenfunction`](@ref)). Its image is

```math
w_j \circ M = \lambda_j \left( w_j + (Lw)_j + \tfrac{1}{2}(L^2 w)_j + \cdots \right).
```

Define the phase advance ``\varphi_j`` by ``(Lw)_j = i\varphi_j\, w_j``. If the
higher terms are the powers, ``(L^k w)_j = (i\varphi_j)^k w_j``, the series sums
to

```math
w_j \circ M = e^{2\pi i\nu_j + i\varphi_j}\, w_j ,
```

which is exactly the action-angle law above, with the amplitude dependence in
``\varphi_j(x)`` ([`phase_advance`](@ref)). So:

- ``\nu_j + \operatorname{Re}\varphi_j / 2\pi`` is the amplitude-dependent tune
  ([`tune`](@ref));
- ``\operatorname{Im}\varphi_j`` is the rate at which ``|w_j|`` changes per turn;
  it vanishes on an exact invariant torus;
- ``|w_j|^2/2`` is the approximate action ([`action`](@ref),
  [`invariant`](@ref)), equal to the linear action ``J_j`` at small amplitude.

The functions ``w^{(k)} = L^k w`` form a chain ([`chain_function`](@ref)). After
``t`` turns, ``w_j \circ M^t = \lambda_j^t \sum_k t^k w^{(k)}_j / k!``; how closely
``w^{(k)}_j / w_j`` follows ``(i\varphi_j)^k`` measures how coherent the
approximate torus is.

This construction is the square-matrix method of L. H. Yu read as a Koopman
eigenproblem; the next sections relate it to the other methods.

## One matrix, several methods

All of the perturbative methods in Konda are statements about the same matrix
``K`` in normal coordinates. They differ in which invariant subspace they
take and in how they read it. The other methods use ``K`` only for a first
guess, or not at all, and serve as independent checks:

| Method | In Koopman terms | Function |
|:---|:---|:---|
| Square-matrix method (Yu) | Jordan form of ``K`` on the subspace of ``e^{i\mu_j}``: ``UK = e^{i\mu + \tau} U``, chain ``w_0, w_1, \dots`` | [`jordan_form`](@ref) |
| Koopman eigenfunction | the same subspace, ``WK = BW``, phase advance from ``\log(B/\lambda_j)`` without a Jordan basis | [`koopman_analysis`](@ref) |
| Polynomial approximate invariants | the subspace of the eigenvalue 1 | [`approximate_invariants`](@ref) |
| Normal form | order-by-order conjugation ``G \circ A = A \circ N``; ``A^{-1}`` holds the same eigenfunctions | [`normal_form`](@ref) |
| Harmonics and resonance lines | the subspace of ``\lambda^{\mathbf{n}}`` for any integer vector ``\mathbf{n}`` | [`koopman_subspace`](@ref) |
| Invariant flows | frequencies from given invariants, no expansion | [`invariant_flow_tunes`](@ref) |
| Convergence map (Wan and Hao) | the torus of the map itself, iterated in the angles of the eigenfunctions ``\mathbf{w}``; ``K`` enters only through ``\mathbf{w}`` | [`convergence_metric`](@ref) |
| Invariant tori by collocation | the torus of the map itself, ``M^q(z(\theta)) = z(\theta + 2\pi\nu)``, as a Fourier series solved by Gauss–Newton; ``K`` enters only through the first guess | [`invariant_torus`](@ref) |
| EDMD | ``K`` fitted to tracking data on the same basis, with the blocks below the diagonal fixed at zero | [`edmd_matrix`](@ref) |
| Fitted invariants | the eigenvalue 1, fitted by least squares over a sample of points instead of expanded at the fixed point | [`fit_invariant`](@ref) |

### Jordan chains: the square-matrix method

The square-matrix method brings ``K`` on the subspace of ``e^{i\mu_j}`` to
Jordan form, ``U K = e^{i\mu I + \tau} U`` with ``\tau`` nilpotent
([`jordan_form`](@ref)). The chain ``w_0, w_1, \dots`` of the longest block,
started from the function with linear part ``z_j``, is the chain
``L^k w`` above, and ``-i w_1/w_0`` is the same phase advance ``\varphi_j``. One
degree of freedom has a single Jordan block; two have several (4, 3, 2, 1 for
the 4-D Hénon map at order 7). [`koopman_analysis`](@ref) reads the phase
advance from ``L`` directly and needs no Jordan basis.

### Eigenvalue 1: polynomial invariants

The monomials ``\prod_j |z_j|^{2a_j}`` have eigenvalue 1. Their subspace
([`approximate_invariants`](@ref)) has **no** Jordan block away from
resonances: ``B = I`` to rounding, so every function in it satisfies
``f \circ M = f`` up to the truncation order. The reason is visible in the
normal form below: these functions are functions of the nonlinear actions,
which the normal-form map leaves exactly invariant, whereas ``z_j``-like
functions pick up the amplitude-dependent phase ``e^{i\mu_j(J)}``, whose
expansion in powers of ``J`` is the nilpotent part.

The invariant led by ``|z_j|^2`` ([`approximate_invariant`](@ref)) is a
polynomial of degree ``n``; ``|w_j|^2/2`` is a polynomial of degree ``2n``.
Both label the same tori, but from the same map the eigenvalue-1 invariant is
**one order less accurate**: both are exact up to terms of degree ``n + 1``,
but it starts at degree 2 while ``w_j`` starts at degree 1, so at amplitude
``a`` the relative one-turn error grows as ``a^{n-1}`` for the first and
``a^n`` for the second (the test suite measures slopes 4.0 and 5.0 at order 5
on two lattices). The eigenvalue-1 invariant of order ``n + 1`` fluctuates as
little as ``|w_j|^2`` of order ``n``. At small amplitude the gap is large, a
factor 150 on a FODO cell at 1 mm; near the dynamic aperture it closes.

The invariant led by ``J_j`` is unique only up to the other functions of the
subspace: ``\tfrac12 F_{\mathbf e_j} + \sum_{|\mathbf a| \ge 2} \beta_{\mathbf a}
F_{\mathbf a}``, with ``F_{\mathbf a}`` led by ``\prod_k |z_k|^{2a_k}``, is invariant to the same
order for any ``\beta``. This is also the freedom of the recursive construction of
Li, Xu and Hao (arXiv:2501.07568). They solve ``V = K^{\mathsf T} V`` degree by degree in
the phase-space monomials,

```math
(I - A_{dd})\, V_d = \sum_{e < d} A_{de} V_e ,
```

where ``A_{dd}`` is the action of the linear map on the monomials of degree ``d``.
At odd degree ``I - A_{dd}`` is invertible. At degree ``2k`` its null space is spanned
by the products of linear actions ``\prod_k J_k^{a_k}`` with ``|\mathbf a| = k``,
which are the leading terms of the ``F_{\mathbf a}``. Every solution of the
recursion is therefore in the eigenvalue-1 subspace, and the null-space
components chosen at the even degrees are the ``\beta_{\mathbf a}``.

[`approximate_invariant`](@ref) offers four choices (`select`). The default is
``\beta = 0``. The minimum-norm choice is the pseudo-inverse solution of the
recursion. Residual averaging, from the same paper, minimises the Dirichlet
energy of the leading one-turn residual of the truncated invariant over a box,
degree by degree. The fit is least squares on a sample of points. The leading
residual of the invariant truncated at degree ``d`` is
``(I - A_{ee}) V_e`` at ``e = d + 1`` (or ``d + 2`` for odd maps), so it depends
only on the linear map and on the subspace functions.

On the integrable McMillan map, residual averaging and the fit recover the exact
invariant from the order-7 subspace. On the Hénon maps the default is as good as
or better than the two rules of the paper. On the 4-D Hénon map at order 9 the fit
reduces the fluctuation of the default by a factor of 2 near the origin, and by 4 to 9 at
amplitudes 0.15 to 0.45. At order 7 (7 free coefficients instead of 12) it is worse
than the default, for every sample box tried from ±0.15 to ±0.35.

### Harmonics and resonance lines

Any integer vector ``\mathbf{n}`` gives a subspace with eigenvalue
``\lambda^{\mathbf{n}} = \prod_j \lambda_j^{n_j}``
([`koopman_subspace`](@ref)). Its functions evolve with the combination tune
``\mathbf{n}\cdot\boldsymbol{\nu}``; ``\mathbf{n} = \mathbf{e}_j`` is the mode of
``z_j`` and ``\mathbf{n} = 0`` the invariants.

### [Normal forms](@id theory-normal-forms)

The classical normal form ([`normal_form`](@ref)) finds a near-identity change
of coordinates ``u = A(\zeta)`` such that the map in ``\zeta`` keeps only
resonant terms:

```math
G \circ A = A \circ N, \qquad
N: \zeta_j \mapsto e^{2\pi i\,\nu_j(|\zeta|^2)}\, \zeta_j \quad \text{(no resonances)}.
```

Then ``\zeta_j = A^{-1}_j(u)`` obeys ``\zeta_j \circ G = e^{2\pi i\nu_j(|\zeta|^2)}\zeta_j``:
it lies in the same invariant subspace as ``w_j``, solved order by order
instead of by triangular elimination. The two agree where both converge, and
their tunes coincide to the truncation order. The normal form additionally
gives the detuning coefficients ``\partial\nu_j/\partial J_k``
([`detuning`](@ref)).

## Resonances

Near a resonance ``\mathbf{r}\cdot\boldsymbol{\nu} \approx`` integer, some
denominators ``\lambda^\alpha - \lambda_j`` become small and the coefficients of
``w_j`` blow up. The `resonances` keyword of [`koopman_analysis`](@ref) and
[`normal_form`](@ref) moves the monomials that differ from ``z_j`` by a
multiple of ``\mathbf{r}`` into the subspace ``D`` instead of dividing by their
denominators. ``B`` then has several nearby eigenvalues instead of one, the
linear law ``\mathbf{w} \circ M = B\mathbf{w}`` still holds and describes the
resonant motion, but ``|w_j|`` alone is no longer invariant.

[`resonance_table`](@ref) lists the resonances nearest a working point,
[`working_point_diagram`](@ref) maps the distance from the nearest resonance
over the tune plane, and [`driving_terms`](@ref) ranks the terms of ``w_j`` by
size together with the resonance each drives and its denominator.

## Frequencies from invariant flows

[`invariant_flow_tunes`](@ref) goes the other way: it starts from invariants
and finds frequencies without any expansion of the angle. Each invariant
``K_k`` generates a Hamiltonian flow ``\Phi_k(t)`` that stays on the invariant
torus. If the ``d`` invariants are in involution, their flows commute and
every point of the torus is reached as ``\Phi(\boldsymbol{\tau})z_0``. The
method solves for

- the flow times ``\boldsymbol{\tau}`` that reproduce one turn,
  ``\Phi(\boldsymbol{\tau})\, z_0 = M(z_0)``, and
- ``d`` independent closed loops, ``\Phi(T_k)\, z_0 = z_0``,

and returns ``\boldsymbol{\nu} = T^{-1}\boldsymbol{\tau}``, with the loop times
``T_k`` as the columns of ``T``. For one degree of freedom this is Danilov's
formula ``\nu = \tau / T``. With exact invariants (the McMillan maps) the result
is exact to the integration tolerance; with the approximate invariant
``|w_j|^2/2`` it needs one evaluation of the map and no tracking.

## [Invariant tori in the eigenfunction angles: the convergence map](@id theory-convergence)

The eigenfunctions ``\mathbf w = (w_1, \dots, w_d)`` also serve as coordinates
in which to construct an invariant torus of the map itself (Wan and Hao,
Phys. Rev. Accel. Beams **29**, 104701). Parametrise the torus through ``z_0``
by angles ``\boldsymbol\theta`` on a grid of ``n`` points per degree of
freedom,

```math
w_j(\boldsymbol\theta) = \exp\big(i(\theta^0_j + \theta_j + \delta\theta_j(\boldsymbol\theta))\big),
\qquad \theta^0_j = -i \log w_j(z_0),
```

where the imaginary part of the complex ``\theta^0_j`` carries ``\log|w_j(z_0)|``.
Each grid point gives a phase-space point ``z(\boldsymbol\theta)`` by inverting
``\mathbf w`` ([`from_eigenfunctions`](@ref)), and one turn advances its angles
by

```math
\varphi_j(\boldsymbol\theta) = -i \log \frac{w_j(M(z(\boldsymbol\theta)))}{w_j(\boldsymbol\theta)}.
```

On an invariant torus with rotation vector ``\boldsymbol\omega`` the
deformation satisfies
``\delta\theta_j(\boldsymbol\theta + \boldsymbol\omega) - \delta\theta_j(\boldsymbol\theta) = \varphi_j(\boldsymbol\theta) - \omega_j``.
The iteration takes ``\boldsymbol\omega`` as the mean of ``\boldsymbol\varphi``
over the grid and solves this equation harmonic by harmonic,

```math
\delta\theta_{j,\mathbf k} = \frac{\varphi_{j,\mathbf k}}{e^{i\mathbf k\cdot\boldsymbol\omega} - 1},
\qquad \mathbf k \neq 0,
```

then shifts ``\delta\theta`` so that the torus keeps passing through ``z_0``
and repeats. The root mean square change of ``\delta\theta`` in iteration ``m``
is the residual ``r^{(m)}``, and the convergence metric is
``C = \min_m r^{(m)}`` ([`convergence_metric`](@ref)). On a KAM torus the
iteration converges and ``C`` reaches the rounding level; near a resonance the
denominators ``e^{i\mathbf k\cdot\boldsymbol\omega} - 1`` are small, and in
a chaotic layer there is no torus, so ``C`` stays large or the iteration fails.

The construction needs only ``\mathbf w`` to be invertible on the torus, not
accurate: the torus and its rotation numbers are those of ``M``. A map of
``C`` over starting points, the convergence map, is an indicator of regular
motion that costs a few tens of turns per grid point rather than long-term
tracking.

## [Invariant tori by collocation](@id theory-tori)

The convergence map builds a torus in the eigenfunction angles. A torus can
also be written directly in phase space, as a real Fourier series in ``d``
angles,

```math
z(\boldsymbol\theta) = \sum_{\mathbf m \in \mathcal H} \mathbf a_{\mathbf m}\cos(\mathbf m\cdot\boldsymbol\theta) + \mathbf b_{\mathbf m}\sin(\mathbf m\cdot\boldsymbol\theta),
```

with one of each pair ``\pm\mathbf m`` in the set of harmonics
``\mathcal H``. It is invariant under ``M^q``, with rotation vector
``\boldsymbol\nu``, if

```math
M^q\big(z(\boldsymbol\theta)\big) - z(\boldsymbol\theta + 2\pi\boldsymbol\nu) = 0
\quad\text{for all } \boldsymbol\theta .
```

[`invariant_torus`](@ref) imposes this at collocation angles
``\boldsymbol\theta_g`` and solves for the coefficients and ``\boldsymbol\nu``
by Gauss–Newton. A coefficient enters ``M^q(z(\boldsymbol\theta_g))`` through
the tangent map ``DM^q`` at ``z(\boldsymbol\theta_g)`` and
``z(\boldsymbol\theta_g + 2\pi\boldsymbol\nu)`` linearly; ``\boldsymbol\nu``
enters through ``\partial z/\partial\boldsymbol\theta``. The equations are
unchanged by a shift ``\boldsymbol\theta \to \boldsymbol\theta + \boldsymbol\alpha``,
and a family of tori has ``d`` more free parameters, so ``2d`` conditions at
``\boldsymbol\theta = 0`` complete them: ``z(0) = z_0`` for a torus with as
many angles as degrees of freedom, conditions on single coordinates for a
lower-dimensional one, or a fixed ``\boldsymbol\nu`` in place of ``d`` of
them. With twice as many collocation equations as unknowns the system is
solved by least squares, which also excludes solutions that hold only at the
collocation angles.

Nothing is expanded about the fixed point: the error is the truncation of the
series, measured between the collocation angles ([`torus_error`](@ref)), and
the eigenfunctions or a tracked orbit only supply the first guess. Near a
resonance ``\mathbf k\cdot\boldsymbol\nu \approx n`` the harmonics near
``\mathbf k`` grow like ``1/|e^{2\pi i\mathbf k\cdot\boldsymbol\nu} - 1|`` and
the series needs more terms. On the resonance the ``d``-dimensional tori are
replaced by lower-dimensional ones, tori of ``M^q`` with fewer angles.

For a torus with ``d`` angles in ``2n`` dimensions, the tangents
``\partial z/\partial\theta_i`` and the directions ``\partial z/\partial\nu_i``
along the family span an invariant subspace of dimension ``2d`` at each point,
and its symplectic complement, of dimension ``2(n - d)``, is invariant too.
The complement holds the ``n - d`` transverse degrees of freedom. The map is
symplectic on it, so its Lyapunov exponents come in pairs ``\pm\sigma_k``,
``k = 1, \dots, n - d``: ``\sigma_k = 0`` for an elliptic pair (multipliers
``e^{\pm 2\pi i \nu_\perp}``), ``\sigma_k = \log|\lambda|`` for a hyperbolic one
(multipliers ``\lambda, 1/\lambda``), and with two or more transverse degrees of
freedom also complex quadruplets ``\lambda, \bar\lambda, 1/\lambda, 1/\bar\lambda``
(two equal rates). [`transverse_growth`](@ref) follows the tangent maps restricted
to the complement along the torus, on a frame re-orthonormalised by QR at every
step as for Lyapunov exponents, and returns the ``n - d`` growth factors
``e^{\sigma_k t}`` and finite-time rates: bounded on an elliptic pair, exponential
on a hyperbolic one.

## Data-driven Koopman matrices and invariants

[`edmd_matrix`](@ref) fits ``K`` by least squares to pairs of points
``(x, M(x))``, for example from tracking, on the same monomial basis
(extended dynamic mode decomposition). It enforces the block triangular
structure that ``M(0) = 0`` requires. The Taylor matrix is exact near the
fixed point; the fitted matrix is an average over the region the data cover.

[`fit_invariant`](@ref) treats the eigenvalue 1 the same way. Among the
polynomials ``g`` on the monomial basis with unit variance over a sample of
points, it finds the one that minimises ``\sum_x [g(M(x)) - g(x)]^2``: after
the monomials are whitened over the sample, the singular vector of the
smallest singular value of their change along the map. Alternatively it keeps
the terms of a square-matrix invariant up to some degree and fits the rest,
an ordinary least-squares problem. The square-matrix invariant is exact to its
order at the fixed point; the fitted one is accurate uniformly over the
sample, toward the dynamic aperture where the expansion fails.

## Accuracy and convergence

- A map truncated at order ``n`` determines ``w_j`` through degree ``n``, so
  the one-turn error of ``w_j`` starts at degree ``n + 1``: at amplitude ``a``
  it grows like ``a^n`` relative to ``w_j`` itself. Raising ``n`` lowers the
  errors of the invariants and the tunes until the series reaches its radius of
  convergence (see the convergence table in the
  [Tutorial: the Hénon map](@ref)).
- That radius is set by the nearest resonances, through the small
  denominators. `min_denominator` on each mode, and
  [`invariant_fluctuation`](@ref) along a tracked orbit, are the diagnostics.
- The analysis describes the regular, torus-filled part of phase space around
  a linearly stable fixed point. Island chains, chaotic layers and the dynamic
  aperture are outside it; there the tunes from the expansion part from
  tracking (see the end of the [Tutorial: the Hénon map](@ref)).
