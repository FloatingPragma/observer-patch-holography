# Why the distant poles disappear from the six-owner signal

This note supplies the lattice-to-cone step of the [earlier calculation](../cone/README.md#analytic-long-wave-prediction).
The limit is for the **initial second derivative** of a prescribed
six-owner release. The proof concerns finite meshes in a sequence.
It gives neither an error rate at Level 4 nor a continuum assertion about
a typical randomly enrolled journal.

## Claim

Subdivide each edge of the icosahedron into $K$ pitches and each face
into equilateral triangles. Use the all-enrolled c2 chart and c5
preparation. The native refinement sequence has $K=2^l$. Fix a pole.
Take regular hexagon centres on the bisector of an incident sector at
developed distance $R$, with $R\to\infty$ and $R/K\to0$.
With the release, recoil, units and stocks of the
[six-owner protocol](../cone/README.md#the-observation), put
$\alpha=q^2/(4\kappa)$, $\kappa=18$ and $p=6/5$. Then

$$
 R^2(-n\cdot\ddot X)\longrightarrow
 \frac{\alpha e^{-\alpha K_2}}{192}
 \frac{d}{2\pi D^{3/2}} J(p),
 \qquad d=\sqrt3/2,\quad D=3/2.
$$

$K_2$ is the flat infinite-lattice variance cost of the two-hop
difference. $J$ is the angular integral in the earlier calculation,
recalled below. The transverse signal vanishes on the bisector by
reflection. Each one-hop cost tends to its flat value, so the recoil
has the flat limit as well. The unit of $X$ is a face pitch and the
time derivative is in exposure of the common exchange hand. The field
advance is parked during the exposure. Keep all compensating stocks
away from the launch and its fixed local neighbourhood. Use the same
minimum-field dressing separately for each position.

The important issue is convergence of an **odd third difference** of
a covariance. Convergence of finitely many low eigenvalues or of a
smeared field alone would not prove it.

## 1. A uniform estimate on every finite sphere

Let $A_x=\deg(x)/6$, and
$Lf(x)=A_x^{-1}\sum_{y\sim x}(f(y)-f(x))$. Write
$P_t=e^{tL}$ and use the symmetric density
$h_t(x,y)=P_t(x,y)/A_y$. The semigroup parameter $t$ is a spectral
integration variable. No observer has to count it as time.
$M=-A^{1/2}LA^{-1/2}$ is the c2 stiffness, with spectrum in $[0,12]$.
The same notation will be used for the plane. Constants denoted by
$C$ are uniform in $K$ and $R$.

With $2\Gamma(f,g)=L(fg)-fLg-gLf$ the
[finite star calculation](curvature/README.md) gives
$2\Gamma_2(f)=L\Gamma(f)-2\Gamma(f,Lf)\ge0$.
This includes the neighbours of the pole. At no point is this graph
inequality identified with an Einstein tensor. Differentiating
$P_s\Gamma(P_{t-s}f)$ gives $2P_s\Gamma_2(P_{t-s}f)\ge0$.
Integration of the derivative of $P_s(P_{t-s}f)^2$ now yields

$$
 2t\Gamma(P_tf)\le P_t(f^2)-(P_tf)^2.
$$

Thus each nearest-neighbour difference of $P_tf$ is bounded by
$\|f\|_\infty/\sqrt t$, since the individual jump rates are at least
one. For bounded $t$ use $2\|f\|_\infty$ instead. This argument uses
only the product identities on the actual rate matrix.

Let $m(t)=\max h_t$. One endpoint of a maximizing pair has a ball
of radius $m(t)\sqrt{t/2}/(2m(t/2))$ on which the kernel with other
endpoint fixed is at least $m(t)/2$. For $1\le t\le K^2$ this ball
has weight at least a constant times the square of its radius. Indeed
in one incident coarse triangle the largest barycentric coordinate
is at least $K/3$. Transferring up to $\lfloor r/3\rfloor$ of its
units to the other two coordinates gives the required count at any
$r\le K$. Unit total mass therefore implies
$m(t)^3\le C m(t/2)^2/t$. Iteration on dyadic intervals gives
$m(t)\le C/(1+t)$. On the plane the same proof has no upper cutoff.

The graph diameter is at most $5K$ by walking to two original vertices
and between them. A nonconstant eigenfunction of sup norm one has
oscillation at least one. The gradient estimate at $t=100K^2$ gives
$e^{-100K^2\lambda}\le1/2$ and thus a gap at least
$\ln(2)/(100K^2)$. Sandwich the remaining semigroup between two
half-$K^2$ kernels. The squared weighted norms of those rows are
$h_{K^2}(x,x)\le C/K^2$. Hence for all $t\ge0$ the centred kernel
$h_t^0=h_t-1/\sum A$ is bounded by $C/(1+t)$, including the tail.
Use $h_t^0=h_t$ on the plane. Apply the gradient estimate on each
side of the centred kernel at time $t/3$, using the other two thirds
for the two endpoint operations. For unit shifts $b,c$,

$$
 |\nabla_b^x\nabla_c^y h_t|\le C(1+t)^{-2}.
$$

Here and below $\nabla_b$ means a forward difference. Shifts are
compared in one regular developed patch.

## 2. A local derivative bound and the short and long tails

We give details of the interior estimate used below. In a flat patch of
radius $r\ge 4$ a solution of the triangular heat equation, bounded
by $B$ on a backwards cylinder of time length $r^2$, has a first
difference bounded by $CB/r$ in a fixed smaller cylinder. Repetition
on nested cylinders gives $C_j B/r^j$ for each fixed order $j$.
For a kernel satisfying both endpoint equations one can apply this
successively to either endpoint. A difference in one variable still
solves the equation in the other. Time derivatives cost two differences
because opposite neighbours pair.

Here is a discrete proof. Translate the centre to zero. Multiply by
a spatial cutoff $χ$ equal to one in the inner third, zero outside
two thirds, with first and second differences bounded by $C/r$ and
$C/r^2$, from sampling a smooth cutoff. Extend the product by zero.
In the plane heat formula for this product, the initial term gains
$C/r$ from the first difference of the free kernel at time $r^2$.
In the time integral, putting $k$ equal to a differentiated free
kernel, the commutator against $k$ is, up to sign,

$$
 \sum_z f(z)\sum_{w\sim z} (χ(w)-χ(z))k(w)
 =\sum_z f(z)\left[k(z)Lχ(z)+
 \sum_{w\sim z}(χ(w)-χ(z))(k(w)-k(z))\right].
$$

Only the cutoff annulus contributes. For a plane kernel of age $s$,
the sum of absolute order-$j$ differences over distances at least
$c r$ is bounded for each $m$ by

$$
 C_{j,m}(1+s)^{-j/2}
 (1+r/\sqrt{1+s})^{-m}.
$$

To see this, invert its Fourier multiplier on the dual torus. The
exponent is $-s\lambda(ξ)$ with $\lambda=\sum_b(1-\cos(b\cdot ξ))$
over six directions. It has a unique quadratic zero and is bounded
below away from it. Each difference supplies a smooth factor vanishing
to first order there. For $s\ge1$ each order-$k$ Fourier derivative
of the product has integral bounded by $C_{j,k}s^{(k-j-2)/2}$ by
Leibniz' rule, $|\partial\lambda|\le C|ξ|$, and Gaussian scaling.
The same estimates with $s$ replaced by one hold for $s\le1$.
Integrating by parts in a largest coordinate an arbitrary number of
times and summing over lattice annuli proves the bound. For $k$ in the
commutator use orders one and two and $m>2$. Integration over
$0\le s\le r^2$ gives $CB/r$. Bounded radii can always be covered by
enlarging the constants.

Identify the ball of radius $cR$ around the launch with the plane for
a sufficiently small fixed $c$. Call the kernel difference $U_t$,
using **uncentred** kernels. For $0\le t\le R^2$ in a smaller ball,

$$
 |U_t|\le C_m(1+t)^{-1}\left(\sqrt{1+t}/R\right)^m.
$$

Indeed the killed kernels in the patch are identical. Any remaining
path exits during its first half or, by reversibility, during its
last half traced backwards. Bound its remaining kernel by $C/(1+t)$.
Up to that exit the walk is planar. Its coordinate maximal moments of
even order $2l$ are at most $C_l(1+t)^l$ by the martingale maximal
inequality and the moment generating function of the finite-rate
symmetric walk. This proves the claim by taking $2l\ge m$. Use the
interior bound on backward cylinders of radii comparable with
$\sqrt{1+t}$, small enough that their times stay comparable with
$1+t$ (for $t\le1$ take raw differences). It supplies another
$(1+t)^{-j/2}$ for $j$ differences.

At $t\ge R^2$, the mixed two-difference estimate of section 1 already
holds. One more difference costs at most $C/R$ by the interior bound
in a cylinder of radius $cR$. In particular the mixed third differences
of $U_t$ are bounded by $C/(Rt^2)$. This estimate controls *all* the
other exceptional faces, even at times beyond the diameter squared.

## 3. Identify the local limit

In units $1/R$ of the original pitch, every fixed bounded neighbourhood
of the pole eventually lies on a five-sector cone. Let $u=t/R^2$.
Away from the apex, $R^2 h_{uR^2}/d$ converges with spatial differences
scaled by $R$ per order to the regular heat kernel of $D\Delta$ on
that cone. Here $d$ is the area of a lattice parallelogram. The following
argument specifies the choice of extension at the tip.

On compact sets away from the pole and for positive $u$, sections 1
and 2 give uniform bounds on every scaled spatial difference and time
derivative. Interpolate locally and take convergent subsequences on
nested compact sets. Summation by parts identifies each limit of scaled
differences with the corresponding derivative. In overlapping flat
charts the stencil changes by a lattice rotation. The Taylor second
moment $\sum_b bb^T=3I$ gives $D=3/2$. The normalizing factor follows
from the Riemann sum $d\sum A_x/R^2$. The same argument applies on
the plane.

For clarity about the initial and apex conditions, apply the kernels
to any continuous test function compactly supported away from the tip.
The resulting solutions are uniformly bounded by the supremum of the
test function. They attain its initial data uniformly on each compact
annulus, by the same small-time exit estimate used above and continuity.
There is only one bounded such solution. On an annulus compare two
solutions by the maximum principle with a positive multiple of
$C+r^2+4Du-\log r$. This function solves the heat equation for $r>0$,
is positive with a suitable $C$, and diverges at both ends. Send the
two boundaries to zero and infinity, then the multiple to zero.
Consequently the limit agrees with the regular cone semigroup on every
such test. Continuity off the tip gives the claimed kernel convergence,
including all subsequences. No boundary condition from a remote wall
enters this argument.

## 4. Pass through the actual c5 covariance

Let $P$ be a one-hop or a two-hop zero-sum stencil from the release
protocol. At regular sites there is no extra endpoint normalization.
In the cost use

$$
 \lambda^{-3/2}(1-\lambda/36)^{-1/2}
 =\lambda^{-3/2}+\lambda^{-1/2}B(\lambda),\qquad
 B(z)=\frac{(1-z/36)^{-1/2}-1}{z}.
$$

$B$ is analytic for $|z|<36$. The second term changes the
sphere-minus-plane cost by $O(R^{-3})$. Indeed the centred kernel for
$\lambda^{-1/2}$ is bounded after integrating the bound in section 1
against $t^{-1/2}/\sqrt\pi$. Expand $B$ in powers of $M$. Powers
through $cR$ on the regular stencil are identical on the plane and
sphere. Their row absolute sums grow at most as $12^k$ in the
unnormalized rate basis, with only a bounded area ratio in the symmetric
basis. Later terms are exponentially small by the Taylor radius.
For each retained shift the same two differences remain, one at each
endpoint. Integrating their short- and long-time bounds against
$t^{-1/2}$ gives $O(R^{-3})$ uniformly for these shifts.
This step preserves the **full** flat cost in the overlap.

For the leading power use $t^{1/2}dt/\Gamma(3/2)$. The mixed second
difference of $U_t$ now integrates to $O(1/R)$. Compare opposite
corners $P_j$ and $P_{j+3}$. Their mixed second differences have the
same directions after translating the backward stencils to forward
ones. Their difference is therefore a finite sum of mixed third
differences, with bounded translations. Its integral is $O(1/R^2)$.
After multiplying by $R^2$, the contribution below $t=δR^2$ is
$O(δ^{m/2-1})+o(1)$ for $m>2$, and the one above $T R^2$ is
$O(1/\sqrt T)$. This proves that the third-order term can be computed
from section 3 on compact time intervals, then integrated over all
positive $u$. In the exponential overlap the error in replacing the
divided difference by $-\alpha e^{-\alpha K_2}$ is $O(1/R)$.
Multiplying this error by the **odd** cost difference makes it
negligible. Simply taking a first-order Taylor approximation to each
individual overlap would not suffice.

The rest is the [angular calculation](../cone/README.md#the-smooth-correction).
For the difference of continuum kernels integrate with the factor
$d/\Gamma(3/2)$ above and drop a spatial constant. Call the result $H$.
If $a=\partial_{x,n}\Delta_y H$ and
$b=\partial_{y,n}(\partial_x\cdot\partial_y H)$ on the unit diagonal,
the contraction with the six corner moments is $9a/4+3b/2$.
[The finite algebra](../cone/Cone.lean) uses the cancellation of
even terms, the first and second moments of the two bonds and the
symmetry of the kernel. In the angular integral the two derivatives
have respective factors $1$ and $\cosh u$ multiplying
$d/[8\pi D^{3/2}\cosh(u/2)]$. Including the release factor $1/12$
gives precisely the claim with

$$
 J(p)=\int_0^\infty
 \frac{-p\sin(p\pi)}{\pi(\cosh(pu)-\cos(p\pi))}
 \frac{9+6\cosh u}{\cosh(u/2)}\,du.
$$

For $p=6/5$ the integrand is positive and integrable. Thus the signal
is inward for either nonzero charge. A regular planar limit has zero
angular correction. None of these steps identifies an angular defect
with an ordinary material mass.

The estimates also apply to a one-bond cost translated by a lattice
step $z$. Simultaneously translating the kernel arguments gives the
difference $\nabla_z^x+\tau_z^x\nabla_z^y$, where $\tau$ is translation.
After the two endpoint differences, apply this operator $j$ times for
$j=0,1,2$. The same bounds give
$C_{m,j}(1+t)^{-2-j/2}(\sqrt{1+t}/R)^m$ below $R^2$ and
$C_jt^{-2}R^{-j}$ above. Choose $m>3+j$. Thus the translated cost
differences are $O(R^{-1-j})$, with an analytic correction of
$O(R^{-3-j})$. After scaling by $R^{1+j}$ the leading tails are
$O(δ^{(m-1-j)/2}+T^{-1/2})+o(1)$. Section 3 identifies the limit
with the corresponding derivatives of the mixed bond moment of $H$.
All these estimates are uniform on compact regular patches after
rescaling. There is no rate of convergence asserted for the scaled
first difference. This distinction matters in the
[slow projected release](../band_drift/LIMIT.md).

## Background and proof scope

For context see [Cheeger's cone heat kernel](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/cheeger.pdf#page=18)
and [the Sommerfeld construction](https://link.springer.com/content/pdf/10.1007/JHEP04%282010%29101.pdf#page=2).
The finite vertex inequalities and the angular contraction have Lean
checks. The bounds, compactness argument and the passage to the integral
here are mathematical arguments in prose. They are independent of
the numerical quadrature in this folder.
