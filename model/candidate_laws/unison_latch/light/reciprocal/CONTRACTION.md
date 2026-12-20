# A local contraction compatible with observer 8's timings

**2b · Conditional existence.** At home 8 one can keep the tested
timings and realize the first-order area response required by the
[record entropy](STATIONARITY.md). Its magnitude is free in those
timings. There is a specific clock prediction to check if the
entropy and geometry belong to the same ball.

[Geometry calculation](deform.py) · [Numbers](deform.json) ·
[Independent checks](test_balance.py) · [Clock errors](Survey.lean)

## Work backwards from one observer's prediction

Use the [radial clock chart](RETURN.md) on 202612929, with
$c=T=1$, and a small geodesic ball centered at 8 on a static
slice. Set its reference radius to $L=0.005$. Use a local extension
across the screen so the ball is whole. The screen is a station
surface in this description. Neither the extension nor this length
has been measured. The ball contains no neighbouring instrument.
Which comparisons can be encoded in it remains an open premise.

Consider static changes with the optical metric fixed, meaning the
spatial metric divided by the squared lapse stays fixed. Match sites
in that chart. Normalize the time coordinate at 8. Then a change
$f$ in the log clock rate relative to 8 multiplies all spacetime
metric components by $e^{2f}$. For a preparation parameter $q$
write $v=\partial_q f$ at the reference where $f=0$.
Put $S(r)=\sin(Hr)/H$ and $c_L=S'(L)/S(L)$, with $H$ the
curvature scale in the reference chart. Let $A_0,V_0$ be its
rim area and proper volume. For a fixed-volume comparison,

$$
 B=\partial_q A|_V =
 2 A_0 \langle v\rangle_{\rm rim}
 -6c_L V_0\langle v\rangle_{\rm ball}.
$$

Indeed the metric contributes $2\int_{\partial B}v$ to the
area and $3\int_B v$ to the volume. The compensating normal
displacement must integrate to $-3\int_Bv$ on the rim. Its area
contribution is $2c_L$ times that, since the reference sphere has
constant mean curvature. This holds also for a geodesic sphere
whose radius is adjusted to keep volume fixed.

Thus **one weighted clock comparison** suffices on this path if the
optical geometry and proper clocks are established. It uses two
spatial means. A single clock generally cannot measure them.
For an entropy slope $s$ test $s+\eta B=0$. Given one nonzero
calibration, the prediction for another source is
$s_1 B_2=s_2 B_1$. The coupling drops out. For example, with the
first word at 8 as the source, all four changes of the single's
location should give the same response if admitted at the same
volume. The local first write gives a different prediction.

[Survey.lean](Survey.lean) propagates the errors of the two means
and the geometry into this residual. Finite sampling would need
control of interpolation as well as detector errors. The measured
order of a few visits does not supply the means.

## A change invisible to all the tested clocks

On the static slice let $r$ be distance from 8 and $\theta$ the
direction from the axis of its returning hand. Take

$$
 g_\lambda=e^{2\lambda u}g_0,\qquad
 u=-S(r)^2\sin^2\theta
$$

through the ball and a neighbourhood. Multiply $u$ by a smooth
cutoff vanishing by $2L$. This is smooth at the origin since the
square is the sum of two transverse embedding coordinates squared.
Here $\lambda$ has units of inverse length squared.

* At 8 and along its radial geodesic, $u$ and its gradient vanish.
  The hand path and its proper time are unchanged. In the same
  chart the horizon is 0.0209478 away. Projecting the spatial
  three-sphere into areal coordinates gives lower bounds of
  0.05644 to the other radial paths, 0.02626 to the nearest
  appointment and 0.05039 to the nearest loop instrument.
  Each clears the support. These checks use the actual L1 layout.
* Null paths, their coordinate travel times and causal relations
  are unchanged by a positive conformal factor. Both distance and
  local duration scale together, so the prescribed slower channel
  at fixed local speed along the screen keeps its delays too.
  The reconstruction retains the same gate operations and detector
  laws. No invariance of an arbitrary matter field is assumed.
* The proper screen metric between stations changes. One cannot
  also demand an exactly round proper screen everywhere in the
  perturbed chart. The family is a local example of the freedom
  remaining after the recorded timing constraints.

## Area at fixed volume and volume at fixed radius

Write $I_j=\int_0^L S(r)^j\,dr$. The spherical mean of $u$ is
$-2S^2/3$. The preceding identity and the first variation of
geodesic length give

$$
 \partial_\lambda A|_V=-F,\quad
 F=\frac{16\pi}{3}\left[S(L)^4-3c_L I_4\right],
 \qquad
 \partial_\lambda V|_L=-J,\quad
 J=\frac{8\pi}{3}\left[3I_4-S(L)^2 I_2\right].
$$

For the second formula the outward displacement at fixed **proper
radius** is $-\int_0^L u\,dr$ along each ray. Add its swept volume
to the change of the interior measure. Both coefficients are
positive. Indeed $S'(L)I_4\le S(L)^5/5$. With $x=S(r)$ the measure
in $I_4/I_2$ weights $x^2\,dx$ by the increasing factor
$1/\sqrt{1-H^2x^2}$, so its mean of $x^2$ is at least
$3S(L)^2/5$.

On a static slice the normal Einstein component is half the spatial
scalar curvature. With the **unit** normal of each metric its
variation is $-2\Delta u-6H^2u=8+10H^2u$ inside the ball.
Here $\Delta u=-4-8H^2u$ follows by differentiating the two
coordinate squares on the three-sphere. The
[finite-radius identity](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2602)
gives an independent check,

$$
 \int_B W\,\partial_\lambda G(n,n)\,dV=F,\qquad
 W=\frac{\cos Hr-\cos HL}{H\sin HL}.
$$

Integrate by parts twice using $W(L)=0$, $W'(L)=-1$ and
$\Delta W+3H^2W=-3c_L$. The result is
$-2\int_{\partial B}u+6c_L\int_B u$. Numerical quadrature gives
$F=4.187095\times10^{-9}$ and $J=6.978789\times10^{-12}$.
The ratio $3J/(LF)=1.000043$ tends to one as the ball shrinks.
A second check perturbs the metric by finite amounts, solves for
equal volumes and differences the two rim areas.

## What follows if the premise holds?

Let $s$ be the entropy slope for the admitted measurement.
For this example stationarity is equivalent to
$\lambda'=s/(\eta F)$, and predicts

$$
 \eta V'|_L=-s J/F,\qquad
 \eta G'(n,n)_{\rm centre}=8s/F,\qquad
 \eta f'_{\rm transverse}=-s S(L)^2/F .
$$

The last reading is at the fixed reference site on the transverse
rim relative to 8. A positive slope predicts a slower clock there.
It is a one-clock test only for this specified profile. No sampled
clock occupies that site. These are local first derivatives. A
linear extrapolation over the finite preparation steps would need
a coupling and bounds on higher orders.

For the first word the required slope can even be continued locally
to an exact saturated reference. The proper volume has positive
radius derivative at the reference. Solve for the radius at fixed
volume. The resulting area has derivative $-F\ne0$ in $\lambda$.
The inverse function theorem then realizes
$\eta[A(q)-A_*]=K(q)-K_*$ locally. This choice makes the ceiling
hold by construction. It demonstrates consistency only.

There is also a physical restriction on the example. Along a null
ray affine for the reference metric, contraction of the
[conformal Ricci formula](https://arxiv.org/pdf/0806.2683#page=6)
with its tangent $k$ gives
$\widetilde R(k,k)=2e^f(d^2/d\sigma^2)e^{-f}$.
Every nontrivial compact bump along a crossing ray violates null
convergence somewhere, since a convex function constant before
and after the crossing would be constant throughout. This rules
out using this completion as an everywhere positive null-energy
source in ordinary Einstein gravity. The sampled timings alone
cannot enforce that condition.

[Jacobson](https://arxiv.org/abs/1505.04753) uses a small ball
vacuum entanglement variation with the corresponding matter first
law. [Jacobson and Visser](https://arxiv.org/abs/1812.01596)
discuss the finite diamond and its Hamiltonian. A Shannon entropy
of recorded words does not automatically satisfy that matter law.
For the [OPH tensor implication](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2614)
one needs the matched entropy and stress, area and curvature, and
stationarity estimates in the stated frames or a proof covering
them. Once those premises hold the tensor bound follows without
measuring a tiny final attraction separately.
