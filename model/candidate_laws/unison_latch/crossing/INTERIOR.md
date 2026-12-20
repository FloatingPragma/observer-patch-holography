# What would an echo from 18 tell observer 8?

**2a · Observer measurements.** Two static 3+1 dimensional geometries
fit the same two travelling clock readings on Unison Latch. Under the
calibrations below, a light pulse from 8 reflected immediately at 18
would return to 8 after **1.80736 or 1.81365 wall periods**. The echo
is a proposed discriminator. Neither the pulse nor the return time is
in these records.

**2b · Agreement.** On L0 opening 202612743 the ordinary settled
[ruler records](RULER.md) agree on the first 8–18 transfer. The
[controlled readings](read.json) use the same opening and changed
analysers on fully settled replicas. The [clock protocol](PLAN.md)
allows durations of 0.99999324 to 1.00000864 at 8 and 0.99998707 to
1.00001727 at 18, in units of one free turn. Both include one. These
intervals include detector bin allowances. They depend on the chosen
phase branch and the placement of the free turn before the port kicks.
One ordinary pair of signs gives no such precision.

Given the static Einstein assumptions below, both receivers can infer
the same **lower bound on compactness of 0.9843870**. The optical
comparison without the hands gives 0.9754431. These are conditional
requirements on an interpretation of two endpoints. No measured
gravity, universal speed, physical wall or final OPH law follows.

[Calculation](interior.py) · [Input hashes and results](interior.json) ·
[Independent checks](test_interior.py)

## What the comparison assumes

* The observers occupy fixed point stations on a round wall. Its
  radius $R=2.033462$ and the chord $L=1.451168$ use the isotropic
  gauge action and area map in the [ruler](RULER.md). Take the
  proposed gauge speed as the limiting speed, set to one. The station
  directions have $\cos\theta=\sqrt5/3$.
* One active modular increment $\pi/(6\log 3)$ gives a common wall
  period. Local offsets are free. The two opposite journeys get
  budgets $1+\delta$ and $1-\delta$. Interpret each hand as measuring
  proper time along a causal path between these endpoints. Give it
  the whole period, with no other required waypoint, delay or exterior
  shortcut. This comparison covers the endpoints alone. The ordering
  of the other visits and their time cost remain separate questions.
* Consider a regular static spherically symmetric ball with increasing
  areal coordinate $r$, lapse $N(R)=1$ and $F,N>0$. The lapse is the
  local static clock rate per wall period. Include any cosmological
  term in total density $\rho$ and radial pressure $p_r$. Assume the
  Einstein equations, nonnegative density nonincreasing outwards and
  the radial null energy condition $\rho+p_r\ge0$. No exterior
  matching or mechanism supporting the wall is inferred.

Write $C=2Gm(R)/R$ for compactness. In this class

$$
ds^2=-N^2dt^2+dr^2/F+r^2d\Omega^2,\qquad F=1-2Gm(r)/r.
$$

The [static equations](https://arxiv.org/pdf/astro-ph/0012265#page=4)
of Dev and Gleiser give $m'=4\pi r^2\rho$ and
$(\log(N/\sqrt F))'=4\pi G r(\rho+p_r)/F\ge0$. The mean density
inside $r$ is at least the mean inside $R$. Thus

$$
 F\le F_0=1-Cr^2/R^2,\qquad N^2\le F/(1-C)\le F_0/(1-C).
$$

This extends [Relay's optical comparison](../../unison_relay/OPTICAL.md)
to travelling clocks. On every allowed path the proper time can only
increase on replacing $F,N^2$ by $F_0,F_0/(1-C)$. Equality is possible
at uniform density with $p_r=p_t=-\rho$. This static de Sitter patch
gives the extremum of the comparison. Its equation of state is a
choice. Without density monotonicity the [two-clock theorem](TwoClocks.lean)
and the remaining hypotheses give the weaker bound $C\ge0.6780289$.
Both require negative pressure somewhere, since a peak lapse above
one implies $N'<0$ somewhere, hence
$p_r<-m(r)/(4\pi r^3)$ by the radial Einstein equation.

## Sharp bound for the endpoint comparison

Set $H=\sqrt C/R$ and $k=H/\sqrt{1-C}$. For wall time $b$ the
dimensionless hyperboloid inner product of the endpoints is

$$
 Z=(1-C)\cosh(kb)+C\cos\theta.
$$

See the [static coordinates of Spradlin, Strominger and Volovich](https://arxiv.org/pdf/hep-th/0110007#page=7)
and [Spindle's geodesic calculation](../../unison_spindle/SHELL_FLIGHT.md).
For $Z>1$ write $U=\operatorname{acosh} Z$. On the unit hyperboloid
the path between $X_0,X_1$ is

$$
 X(s)=\frac{\sinh(U-s)X_0+\sinh(s)X_1}{\sinh U},\qquad 0\le s\le U.
$$

The coefficients are nonnegative and sum to at most one, so the
path stays inside the wall. It gives **maximum** proper time $U/H$.
Indeed on any future timelike path parametrized by $s=H\tau$,
put $z=X_0\cdot X$. The projection $X_0-zX$ is past timelike of
norm squared $1-z^2$ after departure. Reverse Cauchy–Schwarz gives
$dz/ds\ge\sqrt{z^2-1}$, so $\operatorname{acosh}z$ grows at least
as fast as $s$. The null boundary has $Z=1$.

Inverting gives the minimum wall time for proper duration $d$,

$$
 b_C(d)=\frac2k\operatorname{asinh}\!\left(
 \frac{k}{2}\sqrt{L^2+\frac4{H^2}\sinh^2(Hd/2)}\right).
$$

At $C=0$ take $\sqrt{L^2+d^2}$. The offsets cancel, giving
$b_C(d_8)+b_C(d_{18})\le2$. At equality the extremal ball with
the corresponding offsets and two geodesics realizes the endpoint
data. At equal unit durations the two paths meet at their midpoint.
An extra requirement that the hands meet at unequal durations would
need its own test.

The bound increases with each duration and with the common ruler
scale. To check the inversion, set $x=Hd/2$, $y=kb_C/2$,
$w=\sinh^2x/(\sinh^2x+C\sin^2(\theta/2))$ and $D(x)=x\coth x$,
with $D(0)=1$. Then $y>x$ and $D$ is increasing. At fixed $R,d,\theta$
the derivative of $\log b_C$ with respect to $\log k$ is
$[1+w(1-C)(D(x)-1)]/D(y)-1<0$. At fixed $C,d,\theta$ its derivative
with respect to $\log R$ is $1-wD(x)/D(y)>0$.

Using the lower and upper corners of the reported intervals gives
**0.9843870286 to 0.9843872579 for the required minimum**. The upper
number places no ceiling on the actual compactness. This enclosure
allows correlated errors by keeping the full box. The inputs retain
the ruler's floating-point tolerances. The tests check both signs
within $10^{-10}$ of each root using the inner product at 50-digit
precision. The sharp geometric argument here is analytic. The Lean
file checks the weaker scalar implication.

## Two fits with different predictions

Use the point ruler estimate and the admissible duration one in both
directions. Give the stations equal offsets. The following family
keeps the light paths simple. Choose $k>0$, set
$S=\sqrt{1+k^2R^2}$ and take $0\le q<1/S$. In optical radius $u$,

$$
 ds^2=N^2\left[-dt^2+du^2+\frac{\sinh^2(ku)}{k^2}d\Omega^2\right],
 \quad N=\frac{S-q}{\cosh(ku)-q},\quad \cosh(ku_R)=S.
$$

The areal radius $r=N\sinh(ku)/k$ increases up to $R$. Put
$H=k\sqrt{1-q^2}/(S-q)$, $B=(S-q)/(1-q^2)$ and $A=qB$.
Then $F=1-H^2r^2$ and $N=A+B\sqrt F$. Direct substitution gives
$8\pi G\rho=3H^2$ and isotropic pressure
$(\rho+p)/\rho=2A/(3N)\ge0$. The centre is regular. The pressure at
the wall is nonzero in both examples. A vacuum exterior without
additional support is outside this construction.

For $q=0$ the sharp solution gives the geodesic analytically. For
$q=0.1$ fit $k$, the turning radius and angular momentum $J$ using
the proper time, wall time and bearing separation. With
$r=\sin\chi/H$, energy $E=N^2\dot t$ and $J=r^2\dot\phi$, integrate

$$
 \dot\chi^2/H^2=E^2/N^2-1-J^2/r^2.
$$

Dots use proper time. The turning point fixes $E$ by $\dot\chi=0$.
Split the path symmetrically there. A change of variable quadratic
in the distance from the integration endpoint removes the square-root
singularity. The calculation uses 64 Gaussian nodes and checks with
128. Both examples give timelike geodesics with the three residuals
below $10^{-10}$. Only the first needs the maximality proof.

| Conditional quantity | $q=0$ | $q=0.1$ |
| --- | ---: | ---: |
| Optical scale $k$ | 3.904861 | 3.875752 |
| Compactness $C$ | 0.984387 | 0.999313 |
| Wall pressure divided by density | −1 | −0.471759 |
| Turning radius | 1.844444 | 1.904189 |
| Predicted immediate echo at 8 via 18 | 1.807360 | 1.813655 |
| Predicted one-way antipodal null time, common wall coordinates | 1.418258 | 1.425079 |
| Predicted static centre ticks per wall tick | 8.003107 | 8.715981 |

The spatial optical metric is hyperbolic. Its cosine rule gives
the one-way null time $2\operatorname{asinh}(kL/2)/k$. The echo
doubles this and removes the offsets. The [tests](test_interior.py)
also integrate the second-order equations from the turning point
and shoot a null ray to the same bearing independently of this formula.

The difference of **0.006295 periods** compares these two nominal
fits. A discriminating measurement needs a calibrated pulse and
turnaround, a wall clock resolving that gap and control of the ruler
and phase assumptions. Neither alternative fixes a unique source.
A hand tied to its write, a different signal speed or contact at a
shared boundary can change the premises of the entire comparison.

From the repository root run
`python -m model.candidate_laws.unison_latch.crossing.interior` and
`python -m pytest model/candidate_laws/unison_latch/crossing/test_interior.py`.
