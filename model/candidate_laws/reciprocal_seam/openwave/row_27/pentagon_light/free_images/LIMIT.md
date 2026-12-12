# Two distinct wavefronts before the signal through the pole

The finite propagation rule has a testable optical limit on a particular sequence of fully enrolled spheres. The limit explains why a pulse with no intermediate relay can give two bearings. The proof uses two half flights. It does not assume anything about diffraction at the five-sided centre.

[Detector and data](README.md) · [Midpoint identity in Lean](Midpoint.lean) · [Earlier shortest paths](../geodesic/README.md) · [Registered field step](../../../../SPEC.md)

## The statement in receiver records

Let $K$ be the number of pitches along an original edge and $r$ the number of rings to both stations. Let $r\to\infty$, $r/K\to0$ and $b/r=x$ fixed, $0<x<1/2$. Write $h=1/r$ for **rescaled pitch**. The c2 update still uses $1/3$. Distances below are in units of $r$ pitches. Time is measured on the local calibrated hand at one radian per c3 comparison and then divided by $r$. A common additive origin drops out. The phase calibration, unwrapping aperture and matched event counts are apparatus hypotheses.

Launch an electric loop, with zero initial magnetic field. Use smooth unit-integral spatial weights of radius $\epsilon$ about the transmitter for the loop and about the receiver for the magnetic readout. This can be done by combining mean records from separate localized launches by linearity. Let $h$ tend to zero **first**. As $\epsilon$ then tends to zero, the rescaled magnetic signal has two singular arrivals before a signal through the pole, except when the two lengths coincide. In the transmitter's first sector and the receiver's two developments, write $e=\exp(i\pi/3)$ and take

$$
 a=1-x+xe,\qquad d_+=-1+xe,\qquad d_-=-x+(x-1)e,\qquad
 \rho=|a|=|d_\pm|=\sqrt{1-x+x^2}.
$$

The two lengths and speed are
$$
 L_+=2-x,\qquad L_-=\sqrt3,\qquad c=1/\sqrt6.
$$
The predicted elapsed time is $|L_+-L_-|/c$. The two incoming directions are $0$ and $-30°$ in the same developed receiving frame. Relative to the observed radial pilot they are $\theta$ and $\theta-30°$, where $\tan\theta=\sqrt3 x/(2-x)$. Taking $x=1/6,1/3$ reverses which direction is earlier. The time gap also reverses sign if the rays are labelled by direction.

These statements concern a calibrated profile of mean records. The finite [counter experiment](README.md) uses a single-site impulse and a fixed temporal filter. It tests the predicted separation independently. A continuum point-front limit for that fixed counter, or convergence of the first *nonzero* sample, is not assumed.

## An identity on each closed sphere

Use the c2 face incidence $C$, the diagonal area $A$ and the positive operator $D=A^{-1}C^TC/9$. Let $M=I-D/2$. Use the face inner product with weights $\sqrt3\, h^2 A/2$. The step starting with $E=C f$ gives $V_n=B_n/3$, with $V_0=0$, $V_1=-Df$ and $V_{n+1}=2M V_n-V_{n-1}$. This follows by subtracting consecutive magnetic writes and using the intervening electric write. Since $6A$ is degree, $D$ is self-adjoint with spectrum in $[0,4/3]$ by the edge square bound.

On an eigenvalue $\cos\omega$ of $M$ let $S_j=\sin(j\omega)/\sin\omega$ and $C_j=\cos(j\omega)$, using the continuous value at zero. The symbols $C_j$ are polynomials in $M$, distinct from the incidence $C$. Then $\|C_j\|\le1$, $\|S_j\|\le j$. At the even appointment $n=2k$, the exact reading is
$$
 \left\langle g,\frac{V_{2k}}h\right\rangle
 =-2\left\langle h S_k g,\ C_k\frac{Df}{h^2}\right\rangle .
$$
[ReciprocalSeam.Midpoint.half_step](Midpoint.lean) proves the polynomial identity $S_{2k}=2S_k C_k$ in any ring, directly by the recurrence. Moving the symmetric operator between the two sides uses the stated inner product. Even appointments are dense in rescaled time. For a given physical delay the receiver can compare two marks without knowing the emitter's clock zero.

## Each half flight is a planar initial value problem

Fix $t$ with $ct/2+\epsilon<\rho$ and take $2kh$ near $t$. On ordinary faces the six unit vectors $v_j$ have $\sum v_jv_j^T=3I$ and opposite pairs. Taylor expansion gives
$$
 Df/h^2=-\Delta f/6+O(h^2).
$$
In particular the light speed follows from the local step. Its leading term is isotropic. The weights in the inner product give the area per vertex of the regular triangular grid. A five-sector neighbourhood is a Euclidean cone of opening $5\pi/3$ in this **optical** limit. This follows by unfolding each of its five triangular sectors, with the same stencil across each radial cut. No proper time gradient or three-dimensional spatial volume is identified by that construction.

For each half flight, start on the developed plane with the smooth receiver or source bump. Use respectively initial velocity $g$ with zero displacement, and initial displacement $-\Delta f/6$ with zero velocity. Each planar solution of $u_{tt}=c^2\Delta u$ has support in the disk about its own station of radius $\epsilon+ct/2<\rho$. That disk stays a positive distance from the tip and spans less than $\pi$ in polar angle. It projects injectively to the cone and is locally isometric there. Extend by zero elsewhere. The other poles are outside the neighbourhood for sufficiently large $K/r$.

For clarity, finite propagation of the smooth plane wave here follows also from the support of the planar sine kernel below. No assertion about the fastest lattice walk is needed. At every sampled point the two smooth half solutions have three-level recurrence residual $O(h^4)$ uniformly on compact subintervals of the stated times. This includes the seam of the development. Both fields and all their neighbours vanish at other exceptional sites for small enough $h$. The same estimates hold in weighted norm because the total area of the supports and their one-step margins is bounded.

For velocity data $hS_jg$ the first-step error is $O(h^3)$. For displacement data first use $C_j$ on the sampled initial displacement. Its first step is $M$ applied to that sample and differs by $O(h^4)$. Replacing the initial displacement by $Df/h^2$ costs only $O(h^2)$ by the cosine norm. Each residual at step $i$ enters the error at step $k$ with norm amplification at most $k-i$. Thus for fixed smooth bumps both half solutions converge with error $O(h^2)$ at the sampled times. Rounding the time contributes $O(h)$ for smooth data. The pairing converges by Cauchy–Schwarz and ordinary area quadrature. Constants may grow as $\epsilon$ decreases.

## Why two signals, and why the split is measurable

In the product integral fix the lift of the transmitter. Lift the receiver by all multiples of $5\pi/3$. Each disk spans less than $\pi$, so the intersections occur in disjoint parts, with at most two choices. Here the centre angles are $180°-2\theta$ and $120°+2\theta$, both below $180°$. For either lift the intersection is exactly the planar disk intersection. Indeed, any point in a disk has argument within less than $\pi/2$ of its centre, so two overlapping disks with centres in this range use the same determination of argument at the intersection. Other turns cannot overlap. Each integral therefore equals the **whole** planar half-wave product for that pair, zero included. Reverse the midpoint identity on the plane. The result is the sum of the two planar magnetic responses. On an ordinary six-sector patch only one lift contributes.

For a point source in two spatial dimensions the sine kernel is
$$
 G(t,L)=\frac{\mathbf{1}_{ct>L}}{2\pi c\sqrt{c^2t^2-L^2}},\qquad t>0.
$$
For example, integrate the three-dimensional outgoing kernel $\delta(t-|X|/c)/(4\pi c^2 |X|)$ along the third axis. The two roots give the displayed expression. The three-dimensional formula follows from the spherical mean solution with zero displacement and prescribed initial velocity. Consequently $V/h$ tested as above tends, as a distribution in time, to $\partial_t^2G(t,L_+)+\partial_t^2G(t,L_-)$. To pass to point weights, pair first with a smooth test function in $0<t<2\rho/c$ and transfer both time derivatives to it. The integrable front and positive separation of the stations give continuous dependence on the two centres, for example by substituting $s=\sqrt{c^2t^2-L^2}$. Each singularity survives because the other term is smooth there. There is an interior tail.

For nearby receivers the gradient of each arrival time gives its incoming direction with sign reversed. The plus direction points along the first axis. The other direction in its own lift is at $30°$. Rotate that receiver by $-60°$ to the first chart. This gives the second incoming direction $-30°$. A local six-port detector estimates the same direction by correlating first spatial differences with the temporal derivative. For a resolved smoothed front of the form $F(t-L/c)$, the leading spatial derivative is $-F'\nabla L/c$ and the six-direction second moment is a scalar. Amplitude gradients are of lower order in the short-pulse limit. This is the motivation for the finite estimator. Its accuracy on the measured record is tested separately.

## Which part is gravity?

The opening changes the number and relative bearing of the images. Parallel transport is flat along each individual developed ray. A circuit around their union measures a nonzero angular deficit. The proper time **between** images on a stationary hand has a geometric path contribution even if the clocks elsewhere have identical rates. With these lengths and constant lapse the two paths have no additional propagation delay beyond their individual lengths divided by $c$. The proof supplies no Shapiro residual and no attribution of the deficit to a weighed source. It places the target of a mass experiment at exactly the question of what changes the optical geometry when a local source is changed.
