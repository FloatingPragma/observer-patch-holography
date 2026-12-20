# Which past readings suffice for a close?

**Observer 18 can leave out remote readings using just the round
geometry and the largest side of the triangles.** With the specified
field response, that selection gives exactly the same calculated
closes as keeping the entire past. It covers every input the field
update can need. It allows some inputs too early to predict first
arrivals.

On the two fresh 320-home Unison Latch histories, the calculation
matches **104 of 111** recorded closes within $10^{-9}$. The
[original angular budget](ONE.md) gives 78. Delaying all remote
inputs by one write gives zero. All seven misses also occur with
the full past. The [numerical check](#what-the-receivers-recorded)
keeps these misses in the score.

[Plan](CONE_PLAN.md) · [Reader](cone.py) · [All predictions](cone.json) ·
[Checks](test_cone.py) · [Fresh deliveries](holdout.json.gz) ·
[Tapes](holdout.npz)

## 2a · What each receiver uses

Use one unshifted settled history after delivery. Keep the detector's
current opening offers and its measured transfer. Hide all closes,
hand signs, settings and loop reports. Select other inputs as in the
[single-history experiment](ONE.md). On target write $w$, a source
with bin $b$ supplies its first offer pair if $b\le w$ and its gain
on write $i$ if $i+b\le w$. One active period is conditionally
$\pi/(6\log 3)$ on the origin clock. Arrival of a journal copy is
separate. No perturbed history supplies a measurement.

Treat a contact as an extended instrument with two endpoints. Give
its first loop reading time zero. In the [prescribed frame](chart.py),
place each unit direction $n$ at $(\rho n,\sqrt{1-\rho^2})$ on a
unit three-sphere, with $\rho=0.995$. Subdivide each side at its
normalized midpoint. Let $\alpha$ be the largest endpoint angle of
any single side. For the least angle $\theta$ between an endpoint of
the source and an endpoint of the detector, set

$$
 D(\theta)=2\arcsin(\rho\sin(\theta/2)),\qquad
 B=D(\alpha),\qquad b=1+\lceil D(\theta)/B\rceil .
$$

Set the local bin to zero. For a loop at one vertex use that vertex
as the sole destination. The placement and transfer are supplied.
Only the positions, endpoint labels and one maximum enter the
geometric selection. Transfer graph distances enter a separate audit.

## 2b · Why no required input is late

Consider any chain of $m\ge1$ steps between contacts sharing a polygon.
Each successive pair has a common endpoint. The first and last such
endpoints are joined by the $m-1$ intermediate sides, allowing zero
length where a vertex repeats. Each side spans at most $B$ on the
three-sphere. By the triangle inequality $D(\theta)\le(m-1)B$,
so $b\le m$. For a loop reached at an endpoint of the final side,
include that side as one more possible traversal.

The [field update](../../../unison_loom/connection.py) reads at most
one layer of incident links in each kick. A gain affects its own
close immediately and enters the link drift for the next kick.
Induction gives the chain bound for first offers and for every
recorded gain. Hence the selection suffices at any subdivision for
this transfer with gains given. The argument assigns no propagation
time to a change of the gains themselves. It allows either endpoint
to contribute to one reading. Making that reading available at one
physical point, and timing the other repair operations, would require
additional comparisons.

| Level | Largest angle $\alpha$ | Budget $B$ | Earlier seam pairs | Late seam pairs |
| --- | ---: | ---: | ---: | ---: |
| 0 | 1.107149 | 1.100974 | 0 | 0 |
| 1 | 0.628319 | 0.625070 | 0 | 0 |
| 2 | 0.326366 | 0.324720 | 67,020 | 0 |

At L2, among 230,400 ordered contact pairs including self, 67,020
enter one or two writes before polygon incidence allows them. The
old budget of 0.315 admitted 2,400 pairs late. Among the 77,760
source-to-vertex pairs the new bound admits 25,260 early and none
late. For contact 60, 133 sources enter early. Over 111 fresh target
writes this gives 13,266 additional input uses among 1,300,610.
Count a first pair once and each gain once per target that admits it.
These counts include zero gains. They exclude separate current offers.

Numerically the lifted chord is $\rho\|n_i-n_j\|$. Compute distances
and the maximum from the same chord table. Allow $10^{-12}$ in the
ratio before rounding up, resolving ties toward inclusion. A separate
dot-product check against cosines of integer budgets reproduces all
bins on L0, L1 and L2. The triangle inequality is exact. The numerical
checks cover those three meshes.

## What the receivers recorded

| Unshifted histories | Receiver and contact | Closes | Cone | Full past | Original | Delayed |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| [L0](../ONE.md) | 8 at 8–18 | 140 | 140 | 140 | 140 | 0 |
| [L1](ONE.md) | 8 at 8–11 | 249 | 172 | 172 | 172 | 0 |
| [L2 earlier](fine.json.gz) | 18 at 18–33 | 79 | 79 | 79 | 55 | 0 |
| [L2 fresh](holdout.json.gz) | 18 at 18–33 | 111 | 104 | 104 | 78 | 0 |

On write two of opening 202612911 the recorded close was 2.17630729.
The cone gives 2.17630729 and the original gives 2.20748821.
On 202612912 the three numbers are 2.12281094, 2.12281094 and
2.11994495. The tests repeat these comparisons with graph distances
disabled and all excluded inputs set to invalid values.

Across the 579 target writes the cone and full-past predictions
agree exactly here. The [independent reader](ordinary.py) uses Taylor
matrix exponentials. On 202612911 its first miss is at write 55,
with maximum error below $1.61\times10^{-8}$ over all 64 writes.
All 47 on 202612912 pass. The 77 L1 misses come from the
[previously examined long history](ONE.md). Reusing the simulator's
floating-point order on the unrestricted delivered inputs gives
errors below $9\times10^{-16}$ on both affected runs here. That
diagnostic shares implementation and can depend on numerical libraries.

## What this says about expansion

For the static chart use $a=1/B$ in period units. For a time-dependent
round chart the same selection suffices if each relevant period
satisfies $\int_j^{j+1}dt/a(t)\ge B$. For example
$a(t)=(1-e^{-Ht}/2)/B$ for $H>0$ and $t\ge0$ grows and meets the
condition. A constant scale works too. The triangle argument also
works on the two-dimensional equator with its own largest angular
side. These results constrain which readings a reconstruction may
discard. They do not identify expansion, a third spatial direction
or a gravitational source. The final repair law remains open.

From the repository root run
~~~sh
python -m model.candidate_laws.unison_latch.light.refinement.cone
python -m pytest model/candidate_laws/unison_latch/light/refinement/test_cone.py
~~~
