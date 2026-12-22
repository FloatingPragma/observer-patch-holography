# How much room would a travelling clock need?

**The short controlled trips admit a common 3+1 dimensional
description with a substantial cost.** Under the assumptions below,
some interior sphere must have more area than the boundary. A
forced path in one such geometry realizes the measured timing. The
[released records](RELEASE.md) then defeat extending the same
location and timing prescription to every write.

[Reader](cap.py) · [Bounds and measured routes](cap.json) ·
[Independent checks](test_cap.py) · [Measured duration](TRAVEL.md)

## 2b · A bound even when interior clocks may run faster

Use the [optical cap](../radar/OPTICAL.md) in wall periods with
$x=\sin\chi_b$, $b=\cos\chi_b$, $R=ax$, and wall lapse one.

$$
 ds^2=N^2[-dt^2+a^2(d\chi^2+\sin^2\chi\,d\Omega_2^2)].
$$

Take the prompt midpoint calibration, so $x>0.618$,
$1/a<\arcsin(x\sin72°)\le\chi_b$, and $R>5/(2\pi)$.
Consider a continuous causal path visiting the wall after each of
six periods, at the [recorded patches](FAR_PLAN.md) from 11 to 8
and back. Each arrival and the next departure must use the same
point. These hypotheses are stronger than the two-leg test. They
allow arbitrary motion between visits and any positive spherically
symmetric lapse, even one varying in time.

Suppose the areal radius $r=aN\sin\chi$ never exceeds $R$. Put
$s=t/a$ starting anew at each departure. For one leg define

$$
 f(s,\chi)=\arccos\left(\frac{\cos s-b\cos\chi}{x\sin\chi}\right).
$$

The causal inequality gives $|\chi-\chi_b|\le s\le1/a<\chi_b$.
Inside the radial cone, differentiation gives $f_s>0$ and
$f_s^2-f_\chi^2=1/\sin^2\chi$. Thus along a future path,
$df\ge\sqrt{ds^2-d\chi^2}/\sin\chi$, using $ds$ here for the
increment of the dimensionless time. At a null edge replace $s$
in $f$ by $s+\epsilon$ and take the limit from above. This is
allowed since $s<\chi+\chi_b$ along the whole leg.

For proper duration increment $d\tau$ the areal bound gives

$$
 (d\tau/R)^2+|d\Omega|^2
 \le (ds^2-d\chi^2)/\sin^2\chi\le df^2 .
$$

Integrate by the Euclidean triangle inequality on the pair of
nonnegative increments. The endpoint angle is at most the angular
path length. Each leg therefore has
$(\tau_i/R)^2+\theta_i^2\le A^2$, with
$A=f(1/a,\chi_b)=2\arcsin(\sin(1/(2a))/x)$.
Summing the six vectors and using the [patch separation](PATCH.md)
$\sum\theta_i\ge 2\alpha$, $\alpha=58.2825\ldots°$, gives

$$
 \tau\le6R\sqrt{A^2-(\alpha/3)^2}.
$$

All angles in the formula are in radians. To bound every admitted
cap put $z=\sin(1/(2a))/x$. Then

$$
 g=A^2-1/R^2=4[\arcsin^2 z-\arcsin^2(xz)/x^2].
$$

The power series of squared arcsine has positive even coefficients.
After the quadratic cancels, each term increases with $z$ and
decreases with $x$. The upper bound
$z\le\sin(\tfrac12\arcsin(x\sin72°))/x$ increases with $x$ by
the half-angle formula. On each interval cut by
$0.618,0.7,0.8,0.9,1$, use the right endpoint for the bound on
$z$ and the left endpoint for $x$ in $g$. [Outward rounding](cap.json)
gives $g<0.069$ throughout. Hence

$$
 \tau<6\sqrt{1-(5/(2\pi))^2[(\alpha/3)^2-0.069]}<5.91203.
$$

The [clock comparison](TRAVEL.md) requires at least 5.9919 periods
if the hand measures proper time and the surrounding durations
match. More generally $r\le K R$ for $K\ge1$ multiplies the upper
bound by $K$ upon replacing $d\tau/R$ by $d\tau/(K R)$ above.
Thus some $r/R>1.0135$ would be needed. This is a conditional
constraint on the proposed worldline. An internal transfer need
never visit a physical wall at all.

## 1 and 2a · A conditional example for every controlled route

Use the earlier example $x=\sqrt3/2$, $R=0.95$. Keep radar
sources at edge midpoints. Put hand endpoints at face centres.
The [reader](cap.py) checks 600 visible radar times in the archived
bin table, omitting 96 silent directions. It independently follows
both labels on all 1,224 new deliveries. It finds 7,488 moves.
Every move joins adjacent faces and each hand moves at most once
per write. The measured chart gives the same angle
$\theta=\arccos(\sqrt5/3)$ for every move to rounding precision.

Here is a supplied interior that realizes those durations. Write
$u=\cos\chi$, set $N^2=1+20(u-1/2)$ and keep a waiting hand at
rest. During each unit move follow the shorter angular great circle
at constant rate $\theta$ with
$\chi(t)=\pi/3-4h t(1-t)/a$, $0\le t\le1$.
The proper duration is

$$
 \int_0^1 N\sqrt{1-16h^2(1-2t)^2-a^2\theta^2\sin^2\chi}\,dt.
$$

For $0\le h\le1/8$ the speed squared stays below 0.731.
At zero depth the duration is 0.72071. At depth $1/8$ the
integrand is symmetric and increases on the first half. The sum
of its values at $k/32$ for $k=0,\ldots,15$ divided by 16 is
a rigorous lower bound above 1.0206. Continuity yields one common
depth giving duration one. Numerically $h=0.09624847$ works.
With the same path and unit lapse the duration falls to 0.70840.
Mirror paths at the last exchange meet halfway. The construction
interpolates closing locations and the counts of turns. It assigns
no physical duration to an individual port rotation. It cannot
predict signs without the separate [phase response](PHASE.md).

## The gravitational cost of this choice

Use the Einstein equation with zero explicit cosmological term to
**infer the stress required** by this metric. Let $y=10/N^2$,
$v=3y^2(1-u^2)$. Substitution in the
[conformal curvature formulas](../radar/OPTICAL.md), or the
[proper radial equations](test_cap.py), gives in units
$1/(8\pi G a^2 N^2)$

$$
 \rho=3+6yu+v,\qquad p_r=-1-4yu+v,\qquad
 p_t=-1-4yu-v .
$$

The density exceeds both absolute pressures. The strong energy
condition fails since $\rho+p_r+2p_t=-6yu<0$. The radius derivative
with respect to proper radial distance is $u-y(1-u^2)$. It goes
from one at the centre to **−7** at the wall. The corresponding
spherical mass satisfies $2Gm/r=1-(-7)^2=-48$ there. The wall
pressure is nonzero. This is a local metric with no specified
exterior or physical support for the wall. The moving paths also
require forces. On a free geodesic the ratio of conserved angular
momentum to energy would be $a^2\sin^2\chi\,d\phi/dt$, which
varies here.

This example shows how limited timing compatibility can be. The
lapse, forces, localization and stress were supplied or calculated
from the chosen geometry. A measurement of the same source predicting
a new clock or free-motion response remains open. Even the sign of
volume change is undetermined. These paths stay at $u<0.6$.
A smooth change of lapse supported at $u>0.6$ can increase or
decrease volume over a finite interval without affecting their
clocks or any null arrival time. A sufficiently small smooth
perturbation there preserves the strict dominant energy inequalities
by continuity on compact support.
