# Which gravity can a regular ball carry?

**2b · A necessary test.** A field carrying positive integrated
energy cannot have the initial boundary curvature used in the
[local solution](../wall_balance/COLLAR.md) if that solution
fills a regular ball close to flat space. This is an obstruction
to those initial data. There is a different weak gravitational
continuation with a regular centre.

## The energy test

Write the metric as $\eta+g p+O(g^2)$, with positive coupling $g$,
zero vacuum reference and signature $-+++$. Use the conditional
classical mean $\phi$ of the [regular wave](WAVE.md) as a
conformal scalar source. Assume Einstein balance. At first
order the spatial scalar curvature is $2gT_{00}$ by the
Hamiltonian constraint, since the time extrinsic curvature
starts at zero. In the unit ball the integrated improved energy is

$$
M=\int T_{00}=\frac12\int (\phi_u^2+|\nabla\phi|^2)
-\frac16\int\Delta\phi^2
=\frac12\int (\phi_u^2+|\nabla\phi|^2)+\frac{\beta}{3}\int_{S^2} f^2.
$$

Use the outward normal and the Robin condition at the sample.
$f$ is the wall trace. This formula presumes the same condition
on any additional angular modes. For every degree, subtract
the harmonic extension $r^\ell f_\ell$ from the actual field.
The remainder vanishes at the boundary and its gradient is
orthogonal in the ball to the gradient of the harmonic extension
by integration by parts. Thus $M$ is bounded below by the sum
of $(\ell/2+\beta/3)\int_{S^2} f_\ell^2$ over any measured degrees.

For an unforced flat scalar with this Robin condition at all
times the conserved energy is instead
$E=M+(\beta/6)\int_{S^2}f^2$. Differentiate the kinetic and
gradient terms and insert the boundary flux to verify conservation.
The energy floor then uses $(\ell+\beta)/2$ in place of
$\ell/2+\beta/3$. At the old initial preparation $E_0=\sum U_0^2/2$
since the radial functions have unit norm. Extra initial energy
would change this test.

Take the mean $y$ of the closing and the next opening average
projected into each degree. Use every paired label. With $N$
labels, $\sum\|y\|^2/1.5$ is noncentral chi-square with
$N(2\ell+1)$ degrees of freedom and noncentrality
$\sum\|P\|^2/1.5$. Multiply the inferred mean squared electric
signal by $S/B^2$, where $S=j_\ell(q)^2/N_j$, to get the
angular **integral** of $f_\ell^2$. This assumes the reported
signal gives the actual boundary value. Invert both tails at
$0.01/(33\cdot4)$ for simultaneous 99% coverage. The
[reader](measure.py) uses neither loop nor magnetic prediction
for these bounds. The central difference-of-meters noise checks
have upper tails 0.043 to 0.857.

| [Panel](results.json) | Lower bound on mean $M$ | Lower bound on mean $E$ | Mean initial budget | Individual budgets exceeded |
|---|---:|---:|---:|---:|
| Earlier neutral | 0.753 | 0.810 | 0.586 | 4/8 |
| Earlier unconditioned | 0.834 | 0.898 | 0.940 | 5/8 |
| Earlier paired | 0.874 | 0.942 | 0.579 | 3/4 |
| New unconditioned | 0.636 | 0.681 | 0.605 | 0/4 |
| New neutral | 0.654 | 0.701 | 0.318 | 3/4 |

Floors round down. Pool by number of paired labels. The budget
test permits changes of radial shape that keep the proposed trace
gain. The [free evolution test](README.md) fixes the two initial
radial multiplets and is more restrictive.

## Test the first closing of the old solution

On the round unit cut let $H$ be outward spatial mean curvature
and let a prime denote the derivative at $g=0$. In flat background
notation write $p_T$ for the tangential restriction. Then

$$
H'=\tfrac12\partial_r\mathrm{tr}_T p-
\mathrm{div}_{S^2}p_{rT}-p_{rr}.
$$

This follows by varying the unit normal and the surface area
element. The tangential trace uses orthonormal directions parallel
along each radius. The divergence theorem on a regular ball gives

$$
\begin{aligned}
\int_B \mathcal R' &=
\int_{\partial B} (2p_{rr}-\mathrm{tr}_T p-\partial_r\mathrm{tr}_T p),\\
\left(\int_{\partial B}H^2\,dA\right)' &=
\int_{\partial B}(4H'+2\mathrm{tr}_T p)=-2\int_B\mathcal R'=-4M .
\end{aligned}
$$

A first-order displacement of the sphere leaves the second
identity unchanged. Pull back to the fixed ball, where a pure
infinitesimal coordinate change has zero linearized scalar curvature.
The time part of the mean curvature vector contributes only at
second order. Equivalently, the [Hawking mass](https://arxiv.org/abs/1310.8638)
has derivative $M/(8\pi)$ in these units. This gives an optical
comparison using the areas and both null expansions on the cut.

The old data prescribe $C=1$, the round metric and zero mixed
term at the first closing, so $H=2$ and the left side is zero.
Yet the conditional first trace on **every** history has a
positive harmonic lower bound, at least 0.108 in [the calculation](results.json)
under `forecast.lower.first`. That is a prediction from the
calibrated comparisons. The meter-only **time average** above
does not by itself establish positivity at the first sample.
The contradiction applies to a smooth family about the ordinary
flat ball with the stated stress and no extra inner boundary.
It leaves the local construction intact. [Finite algebra](Interior.lean)

## Construct a different metric throughout the ball

Here is an explicit first variation, including during the drive.
Use [plane profiles](WAVE.md) with $s=u-n\cdot x$, $t=u-m\cdot x$,
covectors $k=ds$, $l=dt$, $D=1-n\cdot m$ and
$L_{ab}=(k_a l_b+l_a k_b)/2$. Average the following expression
for $p_{ab}$ over both directions independently with normalized
solid angle.

$$
\frac{L_{ab}F_n(s)F_m(t)-k_a k_b F_n(s)F_m(s)}{D}
+\frac{\eta_{ab}}6 F_n(s)F_m(t).
$$

The subtraction is a pure gauge plane wave. The combined
numerator vanishes at least linearly in the angular separation
even after any finite number of spacetime derivatives on a
compact domain. The remaining inverse-angle singularity is
integrable. At $n=m$ no point value is needed. This gives a
smooth metric perturbation including the centre. Its inputs
obey the same prefix bound as the wave in the reconstruction
region. It makes a specific choice of free gravitational data.

The first fraction obeys the linear harmonic gauge condition.
Use $k^a L_{ab}=-Dk_b/2$ and $\mathrm{tr}\,L=-D$.
Acting with $-\Box/2$ therefore gives its linearized Ricci
tensor $L_{ab} F_n'(s)F_m'(t)$. The last metric term adds
$-\partial_a\partial_b\phi^2/6-\eta_{ab}\Box\phi^2/12$ after
averaging. In total

$$
\mathrm{Ric}'_{ab}
=\partial_a\phi\partial_b\phi-
\tfrac16\partial_a\partial_b\phi^2-
\tfrac1{12}\eta_{ab}\Box\phi^2 .
$$

This is the traceless improved stress on $\Box\phi=0$.
The [independent contraction](waves.py) tests the individual
second derivatives without invoking harmonic gauge. The
[volume calculation](VOLUME.md) also uses the metric directly.

## How far does weak coupling take this?

For each **fixed finite** record these first variations have
a classical small-coupling interpretation. Here is one existence
argument. It permits incoming exterior data. It gives no
independent evidence for that exterior or physical coupling.

First omit the last conformal term of the metric. Use the
minimally coupled scalar equations
$\widetilde{\mathrm{Ric}}=g\,d\psi\otimes d\psi$,
$\widetilde\Box\psi=0$. The remaining perturbation solves
the linearized metric equation with $\psi_0=\phi$. Pick a
finite initial spatial ball so large that the past of the
whole tested slab stays inside it with a strict margin at
speed two. Evaluate the plane data on this initial ball, using
the full history to set the incoming exterior profiles.

Use the induced three-metric and second fundamental form to
first order and the leading scalar Cauchy data. The constraint
residuals are $O(g^2)$. Correct the metric by $a\delta_{ij}$
and the second fundamental form by
$\partial_i b_j+\partial_j b_i-2\delta_{ij}\mathrm{div}\,b/3$,
with zero Dirichlet data for $a,b$. At zero coupling the
derivative of the scalar and momentum constraints in these
variables is $-2\Delta a$ and
$\Delta b+\nabla\mathrm{div}\,b/3$, up to the momentum sign.
Both Dirichlet operators are invertible by coercivity and
elliptic regularity. The implicit function theorem in sufficiently
high Hölder norms supplies corrections of order $g^2$.
These are initial constraints, with no imposed timelike boundary.

Use [local Cauchy stability](https://arxiv.org/abs/gr-qc/0203012)
in wave coordinates. On the fixed slab use the rescaled scalar
$\sqrt{g}\,\psi$, with small smooth initial data. One can
extend the reduced data smoothly with a cutoff beyond the
needed domain and use constraint propagation only inside its
domain of dependence. Choose initial lapse and shift to
first order from the harmonic perturbation and their time
derivatives from the gauge condition. Smooth dependence on a
fixed time interval, allowing extra derivatives of initial data,
gives the displayed first variation by uniqueness of the
linearized problem. The leading scalar solves the ordinary
wave equation. The metric perturbation is even and the rescaled
scalar odd in $\sqrt g$ with these choices.

Finally use the [Bekenstein transformation](https://arxiv.org/pdf/1301.6794#page=9)
on the branch near zero,

$$
\mathbf g=\cosh^2(\sqrt{g/6}\,\psi)\,\widetilde{\mathbf g},\qquad
\phi_g=\sqrt{6/g}\tanh(\sqrt{g/6}\,\psi).
$$

The metric gains precisely the conformal term above. With
sufficiently small coupling the timelike station clocks and
field samples approach the tested ones. The finite noise scores
are continuous with strict margins. No nonzero numerical coupling
has been certified through the run. The tables concern the
leading field and the **derivative** of geometry. Exact finite
coupling changes the clocks and samples. This Cauchy argument
uses future driver information in exterior initial data. Only
the leading wave and metric calculation inside the chosen radius
has the stated prefix construction. A causal nonlinear boundary
law and its calibration remain open.
