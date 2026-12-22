# How far away can the responding detector be?

**2a · Origin clock.** Observer 13 can compare its own offer during
write 3 and its own fourth contact record on 13–14. The response to
the [controlled intervention](README.md) runs through detector 5.
Under a local signal interpretation both legs together fit in at most
two origin periods. The records give a window, with no exact emission
time, turnaround delay or measured light speed.

**2b · Agreed comparisons.** On one and the same extended history we
can also bound the relative rates of two stationary clocks, allowing
unknown offsets. This is enough to test the proposal that 13 is the
centre of its own ball and 5 lies on its rim. The records leave closer
placements open.

[Clock plan](CLOCK_PLAN.md) · [Executions](extend.py) · [Reader](clock.py)
· [Results](clock.json) · [Clock inequalities](Clock.lean)

## What enters the inference?

* At each home the supplied modular reference advances by
  $\pi/(6\log 3)$ per active write. In the following test an affine
  clock assigns $a_i+k b_i$ to the close of write $k$, with $b_i>0$.
  This is a proposed time coordinate for comparing stationary records.
* Assign the fresh lower offer to 13 within its third interval and the
  detector decision to 5. Require causal propagation to that decision
  and back to 13 by its fourth close. Prearranged inputs, a distributed
  comparison with no localized turn at 5, or a nonlocal priority service
  would change this inference. The protocol itself can calculate the
  appointment order without propagating a physical ray.
* Use $c=1$ and the [single-history action calibration](SCALE.md),
  $A=R/P\ge1.12079$. Equating this optical period to a local clock
  period is an extra hypothesis in each test. The input measurements
  are the same. The two spatial interpretations are alternatives.

## 13 at the centre

Extend the controls by preserving the vacancy at 13 or 1, a second
vacancy at 19 and a double at 11. The first three loop reports, target
word and target meter agree with the corresponding short controls.
Each extended run executes all 64 active writes, then settles on 65
or 66 after release. Each receiver recovers the same commitments. The
[version rule](../../unison/versions.py) includes the preceding roots
of all three neighbors. Two paths through these actual active records
are

$$
 (5,1)\to(19,2)\to(14,3)\to(13,4),\qquad
 (13,61)\to(14,62)\to(19,63)\to(5,64).
$$

Here a pair labels a home and a local write. These dependencies
concern commitments. Full payloads can be read later. If each copy
requires its predecessor, then

$$
 a_5+b_5\le a_{13}+4b_{13},\qquad
 a_{13}+61b_{13}\le a_5+64b_5 .
$$

Adding cancels the offsets. Hence $Z=b_{13}/b_5\le63/57$.
No hop has been assigned a length or a transit duration.

Now place 13 at the centre. Use the proper period $P_5$ at 5 as the
scale period $P$. Use time normalized to 5 and let $M$ bound radial
coordinate speed in those units. If 5 lies at areal radius $xR$,
the two legs and the clock bound require

$$
 x A \le M Z,\qquad Z\le 63/57.
$$

Using the unrounded calibration bound, $M=1$ permits at most $x=0.98614$ after rounding up.
The **rim** assignment $x=1$ requires $M\ge1.01405$.
For example the reference product $p=1/9$ gives $A\simeq 2.0335$.
With $x=0.4$ and $M=Z=1$ both time inequalities hold, since
$xA<1$. This example gives no full embedding of the other events.

**If imports and the return share the same causal cone**, let $D$
be a common lower travel time per leg in periods of 5. A path through
intermediate homes still has to span both endpoints. Each of the two
copy chains costs at least $D$, and the return costs at least $2D$.
Thus $57 Z+2D\le63$ and $D\le Z$, giving $D\le63/59$. In the flat
interpretation take $D=xA$, so $x\le0.95271$. This extra comparison
only applies if the imported commitments have the same localization and
speed constraints as the response.

### What a gravitational explanation would have to predict

For the rim assignment, try a regular static spherical Einstein
interior with positive lapse, nonnegative mass, $F=1-2Gm(r)/r>0$,
$N(R)=1$, and no exterior shortcut. In
$ds^2=-N^2dt^2+dr^2/F+r^2d\Omega^2$ we can take $M=\max N$, since
radial speed is bounded by $N\sqrt F$. The [static equations and
energy assumptions](../OPTICAL.md) give
$(\log N)'=G(m+4\pi r^3p_r)/(r^2 F)$. Include any cosmological term
in the total stress.

* Since the required maximum exceeds the wall lapse, somewhere the
  lapse must fall towards the wall. There $p_r<-\bar\rho/3$ with
  $\bar\rho=3m/(4\pi r^3)$.
* If the two proper periods also agree, $Z N(0)=1$. The return
  requires $M\ge A N(0)>N(0)$. Thus the lapse must rise as well as
  fall. There must also be a region with $p_r>-\bar\rho/3$. A monotone
  lapse of either sign fails this equal-period test.
* Under the radial null energy condition, $M\le1/\sqrt{1-C}$ for
  compactness $C=2Gm(R)/R$. With nonnegative outward nonincreasing
  density the radial optical integral has the stronger lower bound
  $A\sqrt{(1-C)/C}\,\operatorname{atanh}\sqrt C$. It follows by
  integrating the [optical metric comparison](../OPTICAL.md) from
  the centre to the rim. Use the limit $A$ at $C=0$.

| Rim interpretation | Time ceiling per radial leg in wall periods | Minimum peak lapse | Necessary $C$ with radial NEC | With density order too |
|---|---:|---:|---:|---:|
| Causal precedence for copies | 63/57 | 1.01405 | 0.02753 | 0.07950 |
| Copies also subject to the same cone | 63/59 | 1.04963 | 0.09234 | 0.24434 |

The ceiling applies to the common minimum travel time. An actual
one-way leg can include an unequal wait. Lower bounds are rounded
down. The table gives necessary conditions. It provides neither a
stress measurement nor a solution realizing all the clocks.

## Both stations on the screen

A separate interpretation puts each event anywhere in its own
closed round triangle and uses one stationary boundary period at 13
for $P$. The [closest-patch calculation](PATCH.md) gives a sharp
minimum chord $0.97392904\,R$ between 13 and 5, even with different
points for successive visits. In contrast 5 and 14 share a vertex.
The earlier centre-of-patch assumption is unnecessary for 13 and 5.

The two legs need at least **2.18315 periods** in a flat static ball.
Even the elementary projection bound $2R/\sqrt5$ per leg gives
2.00494 periods. This second excess is small compared with possible
calibration errors. The same hypotheses on a static Einstein interior
require peak lapse at least 1.09157 using the sharp chord. The
[finite inequalities](Echo.lean) include a conservative bound using
$R/P\ge1.11$ and chord factor 0.973.

In a spatially flat comoving ball, write
$ds^2=-d\tau^2+R(\tau)^2d\mathbf{x}^2$ and put both patches on the
unit coordinate sphere. The two paths together require
$\int d\tau/R(\tau)\ge2(0.97392904)$ across the available window.
If the same radius floor applies throughout, even a nondecreasing
radius starting above it cannot help. The early loop calibration alone
does not measure that time dependence.

## What would discriminate the interpretations?

Identify 5's fractional depth independently of this return. A bound
above 0.98614 would test the unit cap under the first clock comparison.
A bound below it permits a shorter path. A separate exchange of
identified clock signals would test stationarity and the conversion to
proper periods. Neither a larger set of received records nor an
apparent timing excess measures expansion or gravity on its own.
