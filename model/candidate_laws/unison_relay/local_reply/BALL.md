# One trip fits a curved ball. What would the next trip predict?

At optical radius 0.1 a regular metric can make a freely moving
clock agree exactly with waiting on a return to the neighbouring
patch. With the same times at the wall it predicts **0.0250 fewer
periods** on the opposite trip. The observations allow less than
0.0000069. Allowing a separate time origin at each station rescues
these readings. That rescue has a [test on another journey](LOOP.md).

[Settlements](README.md) · [Angle reader](clock.py) ·
[Thresholds and bounds](clock.json) · [Controls](test_clock.py) ·
[Scalar implications](Chord.lean)

## 1 · Which hand arrived?

On twenty-home Relay take the vacancy hand at 1, a double at 9,
and otherwise single loads. The [driver](clock_runs.py) supplies
a ballot, offer order, selected priority errors and full port turns.
The receipts verify the gains and [uninterrupted hand](../watch/PHASE.md)
on every run. During writes 2 and 3 the hand waits at 1, visits
0, visits 5 or visits 12 and returns. On the opposite trip use the
[ten transfers](../watch/ROUND.md). A fifth setting inserts a trip
from 0 to 5 and back during the visit to 0. In all cases the hand
is back at 1 by close 5. It moves to 2 on write 8, crosses at the
meeting on write 9 and is first read at 9. All twenty receivers
can check the contact order and detector signs after delivery.

## 2a · The detector distinguishes the routes

At home 9 use opposed initial phases of the doublet at 1. Each
threshold comes from 22 complete repairs. The laboratory bisects
the final uniform input using the sign recorded by the law. These
are controlled instrument intervals of width $2^{-22}$. One sign
on a spontaneous journey has much less information.

| Trip | Positive threshold at phase 0 | At phase π |
|---|---:|---:|
| Wait | 0.079051 | 0.720949 |
| Neighbour 0 | 0.127591 | 0.672408 |
| Neighbour 5 | 0.143435 | 0.656565 |
| Opposite 12 | 0.024195 | 0.775805 |
| 5 during the visit to 0 | 0.231078 | 0.568922 |

Values show the bracket midpoints rounded to six places. The
[reader](clock.py) uses the full intervals, padding each probability
by $10^{-9}$. An [independent test](test_clock.py) masks all signs,
predicts each threshold from the path and prescribed operations
and checks all 220 terminal outcomes. No predicted probability
enters the measured bounds.

With the [calibrated odd analyser](../watch/RATE.md), equal weights,
coherence, full turns and the same operations at both phases,
$\cos x=5(P_0+P_\pi)-4$. This removes the unknown relative electric
phase independently on each route. Give both signs of the inverse
cosine and every winding in range equal standing. A nominal period
is $\pi/6$ of triplet rotation, with origin reference interval
$\pi/(6\ln3)$ per active write. Within two periods of waiting the
largest absolute difference is 0.000004592 for either neighbour
and 0.000006869 for the opposite visit. The loop differs from
the visit to 0 by at most 0.000004592 within three periods.
An injected 0.001 period shift in the inverse calculation excludes
zero while leaving the sign ambiguous.

The **law** explains the null rotation difference. For exact full
turns the links start as identities and stay scalar within each
block under currents and loop kicks. The unreset hand receives
nine identical free turns, hence $x=9\pi/6$ regardless of route.
The opposition sum has no remaining sensitivity to a block phase.
A clock effect in that phase could go undetected. [Two-frequency
tests on other paths](../watch/DUAL.md) need independent electric
calibration. They cannot be imported as a second reading here.

## 2b · Test a proposed 3+1D description

Use wall light speed one and the following family, specified
[before acquisition](CLOCK_PLAN.md). Put $r=|x|$, $C_0=1+kR^2$ and

$$
 ds^2=N^2(-dt^2+d\mathbf{x}^2),\qquad N=\frac{C_0}{1+kr^2},
 \quad r\le R,\quad 0<R\le0.1,\quad 0\le k\le4 .
$$

Here $R$ is an **optical** radius in wall periods. It is free.
Even five successive neighbouring chords at the face centres
need only $5R\sqrt{2-2\sqrt5/3}<0.357$ light periods. Allow the
electric detector its own latency. This discards its interpretation
as a direct range. It does not explain that latency.

Assume the wall clock gives one period per active write and the
carried rotation measures proper time at the same rate. Hold all
durations outside the compared window fixed. Treat each position
at a close as a fixed wall point. Allow impulses at these visits
without a clock cost and no additional waypoints within a write.
The near legs must maximize duration between the specified events.
The far motion need only be causal. No equality of scheduler time
and physical time was measured. In this family two wall periods
give at most 2.08 proper periods. All possible differences are
covered by the separate three-period searches in the reader.

**What stress would support this geometry?** With no separate
cosmological term, put $F=1/N$. Conformal differentiation gives
$8\pi G\rho=2F\Delta F-3|\nabla F|^2$ and
$8\pi Gp=-4FF'/r+3|\nabla F|^2$ since the spatial Hessian of
$F$ is isotropic. Thus

$$
 8\pi G C_0^2\rho=12k,\qquad 8\pi G C_0^2p=-8k+4k^2r^2 .
$$

The dominant energy condition holds. For positive $k$ the strong
one fails. The areal radius $Nr$ increases with proper radius with
derivative $(1-kr^2)/(1+kr^2)$. A stationary observer needs inward
acceleration $-2kr/C_0$. Release from rest gives outward acceleration.
The wall has nonzero pressure at positive $k$. No exterior, material
source, expansion or gravitational coupling has been inferred.

### Existence and uniqueness for one leg

Let $M_k(T,\theta)$ be the maximum proper time between two wall
points with central angle $\theta$ in wall time $T$. Extend the
positive conformal factor to all space. The causal diamonds are
those of Minkowski space. The [Avez–Seifert result recalled by
Caponio and Minguzzi](https://arxiv.org/pdf/gr-qc/0211100#page=4)
gives a maximizing timelike geodesic for timelike separation.
With $v=\dot x$ the conserved energy $E=N/\sqrt{1-|v|^2}$ gives

$$
 \ddot x=\frac{2k(1-|v|^2)}{1+kr^2}x.
$$

For distinct endpoints $r^2$ is strictly convex, so the open leg
stays inside. The integrand $L=N\sqrt{1-|v|^2}$ is jointly concave
on the ball. It is the increasing concave geometric mean of $N^2$
and $1-|v|^2$. The radial second derivative of $N^2$ has the sign
of $-k(1-5kr^2)$ and the transverse derivatives are nonpositive.
Distinct velocities on a set of positive measure give strict
improvement on averaging. Hence the maximizer is unique.

At $T=1$ the maximum varies continuously with $k$ since lapse
changes are bounded by $R^2|\Delta k|$. It increases strictly by
testing the old interior path. For squared chord length
$q=2R^2(1-\cos\theta)>0$ the flat answer is $\sqrt{1-q}<1$.
On the straight chord $R^2-r^2=q t(1-t)$. Integrating gives

$$
 M_4(1,\theta)\ge \sqrt{1-q}
 \left(1+\frac{4q}{6(1+4R^2)}\right)>1.
$$

Consequently exactly one $k$ matches a unit period for any one
nonzero angle. [Lean](Chord.lean) verifies the scalar bounds,
conditional root theorem, stress normalization and inequalities.
The geometry and variational argument are separate. Numerical
boundary value solves in [clock.py](clock.py) illustrate the roots.
At the adjacent centre angle $\cos\theta=\sqrt5/3$, $R=0.1$
gives $k=1.16074214$ and opposite duration 0.98749910 per leg.
At $R=0.05$ the corresponding values are 1.14994682 and 0.99692795.

### The planned two-angle check

For $k\le1.5$ even an unequal division of the two periods on the
antipodal trip has duration at most
$2(1+1.5R^2)\sqrt{1-4R^2}\le 2-R^2$ by concavity in speed.
For $k\ge1.5$ test a unit adjacent leg with unit endpoint vectors
$a,b$. Write $m=(a+b)/2$, $n=(b-a)/2$, $C=|m|^2$, $S=|n|^2$,
$z=t(1-t)$. Use $x=R[(1-z)m+(2t-1)n]$. Then
$1-r^2/R^2=(4S+2C)z-Cz^2$ and $|v|^2/R^2$ has upper bound
$4S+C$ and mean $4S+C/3$. With $w=\sqrt{1-0.01(4S+C)}$,
use $1-\sqrt{1-|v|^2}=|v|^2/(1+\sqrt{1-|v|^2})$. The leg
gains at least $IR^2$ over waiting, where

$$
 I=w\frac{3}{2.03}\left(\frac{4S+2C}{6}-\frac{C}{30}\right)
   -\frac{4S+C/3}{1+w}>0.10730 .
$$

The measured tolerance on a round trip therefore requires
$R<0.005658$ with synchronized adjacent visits. [Moving the
stations within their patches](ANGLES.md) gives a separate bound.

### An offset that fits the first readings

Instead choose $k$ to fit the opposite legs at unit times. This
root is below 3.5 by the same chord inequality at 3.5. Both
adjacent unit legs now run long by the [angle comparison](ANGLES.md).
Allow their times to be $T,2-T$. At $T=d=R\sqrt{2-2\sqrt5/3}$
the first is null and the total is at most
$(2-d)(1+3.5R^2)<2$ since $d>7R^2$. Continuity gives a timelike
split with total two. Continuity at the null limit follows from
$M_k(T,\theta)\le C_0\sqrt{T^2-d^2}$ and elsewhere from continuity
of time separation in the globally hyperbolic extension.

For $R=0.1$ this fit has $k=2.98119025$ and adjacent wall times
0.094702 and 1.905298. Both neighbours can take the same offset.
The total readings match waiting even though each leg is very
different. The [next test](LOOP.md) asks whether one set of
station clocks can also explain the journey between the neighbours.
