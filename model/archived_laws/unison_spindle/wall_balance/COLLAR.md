# A local 3+1D geometry for the same readings

**2a and 2b · Conditional existence.** On each finite history one can
preserve all the sampled two-band means and solve the classical
Einstein and conformal scalar equations in a neighbourhood of the
entire timelike wall at sufficiently small positive coupling. Each
observer has its own clock on the wall and a local rest space with
two tangential directions and one normal direction. The equations,
the time interpolation and the detector calibration are supplied.
No depth reading establishes the thickness of this neighbourhood.

## Keep every sampled prediction

Use the [ball calibration](../dipole_clock/INTERIOR.md) and its
integer windings. Write $t$ for the origin write label, $u=vt$ for
wall proper time in the supplied chart and $T$ for the number of
active writes. For either angular band set $d=1/3$ (the update step),
$\varphi=vq_\ell$, $k=\sqrt{2-2\cos\varphi}/d$ and
$B=k\sqrt{\varphi/\sin\varphi}$. Use the initial public contrast
$X_0$ and the [conditional calculation](../field_transfer.py) of the
drive $m_a$ from that contrast and transactions. For load change
$J_a$ put $I_a=J_a-dkm_a$. None of these inputs uses the opening
averages, loop reports or closings being predicted.

Interpolate with $\mathrm{sinc}(x)=\sin(\pi x)/(\pi x)$ and

$$
A_T(x)=\sum_{j=1}^T\mathrm{sinc}^2(x-j),\qquad
H_T(x)=A_T(x)^2(3-2A_T(x)).
$$

At integers from $-T$ to $T$, $A_T$ is the indicator of positive
lag and has zero first derivative. Hence $H_T$ gives the same
values with the first three derivatives zero. For each mode take

$$
Q(t)=-\frac{dB X_0}{\varphi}\sin(\varphi t)
+\sum_{a=0}^{T-1}I_a H_T(t-a)
\left[\frac{\cos(\varphi(t-a))}{B}
+\frac{B d^2}{2\varphi}\sin(\varphi(t-a))\right].
$$

At the samples these are exactly the pre-kick values obtained by
adding $(I_a/B,BdI_a/2)$ to $(Q,\Pi)$ and rotating at frequency
$\varphi/d$ for duration $d$, with $\Pi=Q'_t/d$. The first three
derivatives agree with the incoming free solution. Read $P=BQ$,
$X=dP/2-\Pi/B$ and predict the opening, loop and closing by
$P(a),kX(a)+m_a,P(a+1)$.

| [Recalculation](smooth.json) | Scalar reports | Upper tail of squared residual in classical noise units |
|---|---:|---:|
| Neutral | 41,400 | 0.311 |
| Unconditioned | 21,576 | 0.887 |
| Fresh | 39,408 | 0.266 |

The [finite sum](smooth.py) agrees with the direct oscillator
predictions within $4.5\times10^{-11}$ and the first three
derivatives within $3\times10^{-8}$. The [controls](../dipole_clock/INTERIOR.md)
show the importance of the drive. Adding $A_T^2(1-A_T)^2$ to
$H_T$ changes the vector of coordinates half a write into each
history by more than 0.01 in norm and preserves every sampled jet
through order three. Values **between** writes can use future
transactions. This is a retrospective interpolation. It establishes
no causal launch rule between samples.

Let $\sigma$ be the unit sphere metric. In the [aligned real harmonics](../dipole_clock/bulk.py)
use the wall trace

$$
f(u,x)=\sum_{\ell=1,2}\sum_j
\frac{j_\ell(q_\ell) Q_{\ell j}(u/v)Y_{\ell j}(x)}
{\sqrt{\int_0^1r^2 j_\ell(q_\ell r)^2\,dr}} .
$$

Here the radial factors are detector gains. We no longer require
the interior to have the flat ball's radial eigenfunctions. The
wall values and tangential time derivatives determine the selected
readings with this calibration and the given drive. We impose
these data on the geometry. We do not predict them from its backreaction.

## Solve the wall constraints

Use Gaussian normal coordinate $z$ increasing outward and metric
$\mathbf g=dz^2+h_{ab}(z,y)dy^a dy^b$, with $y=(u,x)$ and
$K=\partial_z h/2$. At $z=0$ prescribe only

$$
h=-du^2+\sigma,\quad
K_{uu}=A,\quad K_{ui}=B_i,\quad K_{ij}=C\sigma_{ij},\quad
H=\mathrm{tr}_h K=-A+2C .
$$

Here $B_i$ is a one-form, unrelated to the oscillator gain. At
the wall impose $\phi=f$ and the old curvature-corrected Robin
rule $w=\partial_z\phi=(-\beta-(H-2)/3)f$. Use the [source premise](SOURCE.md)
with zero vacuum reference, $F=1-g\phi^2/6>0$ and

$$
F\,\mathrm{Ric}=gU,\qquad \Box_{\mathbf g}\phi=0,\qquad
U=\tfrac23 d\phi\otimes d\phi-\tfrac16\mathbf g|d\phi|^2
-\tfrac13\phi\,\nabla^2\phi .
$$

The trace then gives $R=0$, consistent with the conformal wave
equation. The normal Einstein constraints by Gauss and Codazzi are

$$
\begin{aligned}
F(C^2-2AC+|B|^2-1)&=gU_{zz},\\
F(\mathrm{div}_\sigma B-2 C_u)&=gU_{zu},\\
F(-\partial_u B_i+\partial_i(A-C))&=gU_{zi},\\
U_{zz}&=w^2/2-|df|_h^2/6+f(Hw+\Box_h f)/3,\\
U_{za}&=2w f_a/3-f(\partial_a w-K_a{}^b f_b)/3 .
\end{aligned}
$$

The scalar wave equation was used in $U_{zz}$. At $g=0$ the
first equation gives $A=(C^2+|B|^2-1)/(2C)$. The derivative of
the residual with respect to $A$ at $(A,B,C)=(0,0,1)$ is $-2$.
Solve analytically for $A$ nearby. In particular
$A-C+1=O((C-1)^2+|B|^2+g)$. The time derivatives in the last
two constraints remain solvable after substitution since the
terms from differentiating $w$ come with $g$. Start with
$C=1,B=0$ at the first closing $u_*=v$.

### Why the solution covers a finite record

Local existence at one time would be insufficient. Write
$g=\epsilon^4$, $C=1+\epsilon^2 c$, $B=\epsilon^3 b$. Then
$A-C+1$ is analytically divisible by $\epsilon^4$. Divide the
two momentum equations by $\epsilon^2$ and $\epsilon^3$
respectively. Invert the time derivative matrix near its
nonsingular value at zero. The resulting first-order equation is

$$
W_u=\epsilon L(u,x,W,\partial_x W,\epsilon),\qquad
W=(c,b),\qquad W(u_*)=0 .
$$

Here $L$ is analytic. To see why the small factor suffices, rescale
each time direction to $u=u_*+s(u_{\rm end}-u_*)$ using its fixed
endpoint. In an angular chart about any point the right side
after removing $\epsilon$ is analytic for complex $|s|\le2$
and small common polydisks in the other variables. The entire
finite sum for $f$ is bounded there and the implicit branch
at zero is uniform on compact sets. The required coupling could
be extremely small.

Cauchy estimates give a coefficientwise majorant for each
component of the rescaled $L$ of the form
$M/(1-s/2)/(1-\sum_j Z_j/r)$ for some $M,r>0$. Here $Z$ lists
the angular offsets, unknowns and spatial derivatives, using a
uniform bound for small complex $\epsilon$. Use the same scalar
majorant for each component. In the majorant equation change
time to $\tau=-2|\epsilon|\log(1-s/2)$. This leaves an autonomous
analytic first-order problem with zero initial data and right
side $M/(1-\sum_j Z_j/r)$. Its power series converges near zero
by the [Cauchy–Kovalevskaya theorem](https://encyclopediaofmath.org/wiki/Cauchy-Kovalevskaya_theorem).
The coefficient recurrence uses only sums, products, spatial
derivatives and integration of nonnegative series. It therefore
dominates the absolute coefficients of the original solution.
For sufficiently small $|\epsilon|$ it covers $|s|\le 1+\eta$
for some $\eta>0$ on smaller angular disks. Uniform convergence
also gives analytic dependence on $\epsilon$.

Take a finite cover of the sphere and glue by analytic uniqueness.
In the original constraints the coefficients at each order have
a triangular linear part at zero coupling. First solve for the
time derivative of the coefficient of $B$, then for that of $C$
using its divergence. With zero perturbation on the initial cut,
only powers divisible by four occur by induction. In particular
$B,C-1,A=O(g)$ on this branch.

## Extend off the wall

Now solve

$$
\partial_z K_{ab}=\mathrm{Ric}(h)_{ab}-H K_{ab}
+2K_{ac}K^c{}_b-gU_{ab}/F,\qquad
\partial_z^2\phi=-H\partial_z\phi-\Box_h\phi .
$$

Here $\nabla^2_{ab}\phi=(\nabla_h^2\phi)_{ab}+K_{ab}\partial_z\phi$.
These are the tangential Ricci equations and scalar wave equation
solved for the highest normal derivatives. The same analytic
theorem applies with $z$ as the distinguished coordinate.
Uniqueness on overlaps and compactness give a common two-sided
neighbourhood for the finite slab.

For constraint propagation put $E=F G-gU$ with $G$ the Einstein
tensor. The tangential evolution and vanishing trace of $U$
give $E_{ab}=-h_{ab}E_{zz}$ and $R=2E_{zz}/F$.
Differentiation using the wave equation gives
$\nabla^\mu E_{\mu\nu}=g\phi R\,\partial_\nu\phi/6$.
Hence the equations for $E_{z\nu}$ are a homogeneous linear
first-order normal system with zero data. Analytic uniqueness
forces them to vanish throughout the neighbourhood.

## Numerical check at the first closing

[The constraint calculation](collar.py) sets the wall data and
computes the required normal derivatives. A separate contraction
from the Christoffel derivatives checks the curvature at all
1,280 fresh station cuts. The [examples](examples.json) use
$g=0.25$ by the [cut rule](PLAN.md). The maximum equation residual
is below $1.5\times10^{-15}$. At home 0 on L2-741171 the two
predicted directional differences are about 0.03011 and −0.01553
in the recorded frame. The isotropic control has zero difference.
This coupling illustrates the cut only. The argument gives no
numerical guarantee for the entire history at that coupling.

Each observer can describe a small ball about itself in the
local spatial tangent directions using the exponential map.
[The area test](READINGS.md) gives a consequence. Analytic
existence gives no stability against arbitrary measurement noise,
regular centre of a global ball, retarded detector dynamics,
quantum continuation, measured coupling or sustained growth.
