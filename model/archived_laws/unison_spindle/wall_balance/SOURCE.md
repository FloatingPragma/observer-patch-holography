# What focusing would the measured quadrupole require?

**2b · At a round cut, compare light pencils pointing along the
wall in different directions.** Give them the same initial area,
expansion and shear, with the same frequency in the local rest
frame. The predicted change of expansion depends on direction if
the two-band field supplies the stress. This prediction uses the
[measured electric power](READINGS.md). No affine beam measurement
enters the input.

## The source premise

Use a unit wall with induced metric $-du^2+d\Omega^2$. The field
$f$ on it is the classical conditional mean in the [Robin
reading](../dipole_clock/INTERIOR.md). Supply a real, massless,
conformally coupled scalar $\phi$ with wall value $f$ and no
other anisotropic source. Take signature $(-+++)$ and positive
coupling $g=8\pi G$ in the chosen units. Adopt the improved
stress [as in Barceló and Visser, equation 2.1](https://arxiv.org/pdf/gr-qc/9908029#page=2).
The OPH [null theorem](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2767)
takes null balance as a hypothesis. For a null tangent $k$ it
requires

$$
F R_{kk}=g\left(\tfrac23(\partial_k\phi)^2
              -\tfrac13\phi\,\nabla_k\nabla_k\phi\right),
\qquad F=1-g\phi^2/6 .
$$

Here $\nabla_k\nabla_k$ means the covariant Hessian evaluated on
$k,k$. The curvature term in the stress is included on the left.
The vacuum term cancels. For the lower bound take $0<F\le1$.
[Tensor.lean](../../../../Lean/ObserverPatchHolography/EinsteinBranch/Tensor.lean)
recovers a form up to a metric multiple from null equalities.
[Composition.lean](../../../../Lean/ObserverPatchHolography/EinsteinBranch/Composition.lean)
also requires conservation, connectedness, a reference and a
physical scale. This test uses necessary consequences of balance
without asserting those premises.

At a wall point write $T$ for the unit time direction. Let $e,v$
be orthonormal directions tangent to the sphere. Average the Ricci
contractions for $T+e$ and $T-e$ and subtract the analogous
average for $v$. The result is $R_{ee}-R_{vv}$. Rotate the pair by
45 degrees for $2R_{ev}$. The root of half the sum of the two
squares is the norm of the angular trace-free Ricci tensor $R^0$.
[Lean](Balance.lean) checks these two cancellations.
For initially identical twist-free pencils the same combinations
of minus the affine derivative of optical expansion give these
readings by the [optical equation](../FOCUSING.md).

For the two normal directions of the angular sphere assume both
second fundamental forms have zero trace-free part. This holds
for the [local construction](COLLAR.md) and for every metric
conformal to the flat ball with unchanged wall clocks and angles.
It makes the trace-free spacetime Hessian on the sphere equal
to the intrinsic one. With $D$ the unit-sphere derivative,

$$
F R^0=g S,\qquad
S=\left[D f\otimes D f-\tfrac16D^2(f^2)\right]^0 .
$$

## An exact angular coefficient

Let $f$ contain a monopole, dipole and quadrupole $q$ only.
Write $\langle\cdot\rangle$ for the angular mean and
$\|A\|_2^2=\langle A:A\rangle$. At each fixed label,

$$
\left\|{\rm proj}_{D^2_0\ell=4} S\right\|_2
=\frac{6\sqrt5}{7}\langle q^2\rangle .
$$

The projection space consists of the trace-free Hessians of the
nine degree-four real harmonics. The argument is short.

1. For such a harmonic $Y$, integration by parts on the sphere
   gives $\langle (Df\otimes Df):D^2_0Y\rangle
   =-\langle\Delta f\,Df\cdot DY\rangle$.
   Terms involving only lower degrees or their products with
   $q$ vanish. To see this for two harmonics, express the product
   of their gradients as half the Laplacian of their product
   plus half the sum of their eigenvalues times that product.
   Only $q^2$ can reach degree four. Since
   $\Delta q=-6q$ and $\Delta Y=-20Y$ the result is
   $60\langle q^2Y\rangle$.
2. Commuting the two derivatives on the unit sphere gives
   $\langle D^2_0Y:D^2_0W\rangle=180\langle Y W\rangle$
   for degree-four $Y$ and arbitrary smooth $W$.
   The improvement therefore subtracts $30\langle q^2Y\rangle$.
   The projection is $D^2_0 H/6$, where $H$ is the degree-four
   part of $q^2$.
3. Write $q=x^\top Qx$ with $Q$ symmetric and trace free.
   Its top square harmonic is
   $H=q^2-4r^2 x^\top Q^2x/7+2r^4\mathrm{tr}(Q^2)/35$.
   Diagonalize $Q$ to $(a,b,-a-b)$. Angular integration gives
   $\langle q^2\rangle=4(a^2+ab+b^2)/15$ and
   $\langle H^2\rangle=36\langle q^2\rangle^2/49$.
   Combining the three factors gives the claimed coefficient.

[Exact polynomial integration](angular.py) checks the harmonic,
its norm, the stress pairing and the Hessian pairing without
the integration-by-parts derivation. The [first-closing check](examples.py)
projects the tensor numerically onto nine independent Hessians.

**Translation to named observers.** The station directions are
the normalized sums of the three received corner vectors per home.
[Positive integration weights](stations.py) reproduce all angular
averages through degree eight. To check this, eliminate $z^2$
by $1-x^2-y^2$. The remaining 81 monomials give a matrix $A$
of values at the 320 homes. Their exact means are $m$. Evaluate
$A^\top(AA^\top)^{-1}m$ in 192-bit ball arithmetic on the
incidence-derived Gram matrix. Every weight lies in $(0.001,0.01)$.
The [file](stations.json) gives rounded weights.

This rule integrates $|S|^2$ exactly. In Cartesian coordinates
$S$ is the trace-free tangent projection of
$B=(2Df_{\rm ext}\otimes Df_{\rm ext}-fD^2f_{\rm ext})/3$
using ordinary derivatives of the degree-two polynomial extension.
With $P=I-xx^\top$, the squared norm is
$\mathrm{tr}(BPBP)-\mathrm{tr}(BP)^2/2$ of degree at most eight.
Thus for each closing the weighted root mean square of the 320
Ricci differences divided by $g$ is at least
$6\sqrt5\langle q^2\rangle/7$, using the two-direction norm
above. Average **these norms** over labels. Opposite signed
differences must not be averaged first.

If the left side has an extra tensor $E$ so that
$F R^0+E=g S$, the same bound holds on the sum of both norms
by the triangle inequality. This prices any other stress,
extrinsic shear times the normal derivative, or error in balance
that would be needed to hide the directional response.
Arbitrary higher fields can change $S$ itself.

## Why changing only the conformal factor fails

The following stronger exclusion permits **arbitrary smooth higher
harmonics**. It requires the electric coefficients to give the
actual first two angular bands of the total wall field. Additional
radial modes hidden by a mode selector could violate this condition.

Suppose the metric is $D^{-2}(-du^2+dr^2+r^2d\Omega^2)$ with
$D>0$ and $D=1$ at the wall, allowing angular and time dependence
inside. In this subsection $D$ denotes the inverse conformal
factor. Let $\phi=D\psi$ with $\psi_r=-\beta\psi$ on the wall
and constant $\beta\ne1$. This is precisely the curvature-corrected
Robin rule in the [comparison](../dipole_clock/INTERIOR.md).
Require smooth one-sided field equations up to the wall between
impulses. Exclude singular wall sources. Allow a vacuum term.

The tangential null Ricci contraction is $2D_r$ in every
direction and the mixed radial-angular component is
$2\partial_A D_r$. The conformal scalar stress on these components
equals the flat improved stress of $\psi$ on the wall. This also
follows by direct substitution. The Hessian of $D\psi$ on a
flat null direction contributes the term $\psi\,D_{,kk}$ at
$D=1$. Terms in $D_{,k}\psi_{,k}$ and $D_{,k}^2$ cancel between
the gradient and covariant Hessian terms, and the curvature
improvement cancels the remaining $D_{,kk}$ term.

Where $f=\psi|_{r=1}$ is nonzero, put $p=1/f$. The flat
improved stress on a null tangent is $f^3/3$ times the flat
Hessian of $1/\psi$ on that direction. Independence of the
choice and sign of the angular tangent implies

$$
(D^2_{\mathbb S^2}p)^0=0,\qquad \partial_A p_u=0 .
$$

Locally $p=a(u)+b\cdot x$ with constant vector $b$. Indeed,
commuting the angular derivatives of a pure-trace Hessian
makes its trace coefficient plus $p$ spatially constant.
After subtracting the constant, the equation along each great
circle is $p''=-p$. The mixed equation fixes $b$ in time.

Put $H=2D_r/g$. The angular Euclidean Hessian along a unit
tangent adds $\partial_r(1/\psi)=\beta p$ to the spherical
Hessian. The tangential null equation therefore reads

$$
3H=(a''+a) f^3+(\beta-1) f^2 .
$$

The normal-angular equation uses
$\nabla_r\nabla_A\psi=-(\beta+1)f_A$ in flat spherical coordinates.
It gives $3\partial_A H=(1-\beta)f f_A$.
Integrating in angle, $2(a''+a)f^3+3(\beta-1)f^2$ must be
constant on the patch. If $f$ varies, this polynomial must be
constant on an interval of nonzero values, which forces
$\beta=1$. The [algebraic check](Balance.lean) uses its first
two derivatives. A smooth nonconstant trace has a nonzero
patch on which it varies, so zeros provide no exception.

The measured angular response contradicts this necessary condition
at $\beta=0.362644$. Neither the flat nor the expanding conformal
test metric is a solution with this sole gravitational source.
The result does not exclude a different boundary condition,
unobserved matter, a quantum stress different from the stress
of the mean, a different metric, or Spindle itself.
