# What would a static interior predict for a clock?

**Calibration update.** The [late switch comparison](../latency/README.md)
separates reception from electric response and excludes one
fixed-delay interpretation across preparations. The inequality
below tests a hypothesis. It gives no evidence on its own that
an interior clock actually runs faster.

**Two returns to home 0 require a clock somewhere inside running
over 6% faster than the wall, or a change to the interpretation.**
This is a prediction conditional on the radar bins measuring
fastest travel up to a common latency and on a released hand
measuring proper time. If instead the interior runs no faster
than the wall, the effective delay in the more distant radar
measurement must exceed that in the nearer one by **over 0.9602
wall periods**. A six-return comparison strengthens the delay
bound to 0.9627. No interior detector has measured either a lapse
or a gravitational source here.

[Measured returns](README.md) · [Inversion and controls](INVERSE.md) ·
[Range calibration](FLOW.md) · [Reader](geometry.py) ·
[Bounds](geometry.json) · [Lean implications](Budget.lean)

## 1 and 2a · Which records enter?

The [training data](receipts.json) repeat ordinary L0 Relay
openings with only the input phase and final detector draw
controlled. Route, preceding signs and recorded port operations
match the original trials through the read. The contact words and
openings locate the tag and determine the calibrated transport.
Take the **lowest** total rotation over all surviving branches,
in nominal periods. The additional port settings and the held
phase play no part in these lower bounds. Home A prepares the
hand, B holds it at the first close, A reads it at the second.
These are six separate two-write returns selected retrospectively.

| Archive key | A | B | Lower bound on total | Upper bound on one-way optical time if lapse ≤ 1 |
|---|---:|---:|---:|---:|
| 202612270 | 3 | 4 | 1.999988 | 0.003411 |
| 202612354 | 2 | 3 | 1.999953 | 0.006812 |
| 202612336 | 9 | 2 | 1.999972 | 0.005262 |
| 202612295 | 9 | 18 | 1.999986 | 0.003659 |
| 202612279 | 18 | 13 | 1.999799 | 0.014176 |
| 202612408 | 14 | 13 | 1.999984 | 0.003955 |

We use the full intervals. In particular the first and last
experiments constrain only the sum. No common division of time
between the legs is used. Each origin uses its reference interval
$\pi/(6\ln3)$ per active write, counting preparation to second
close as two periods at that station. The separate angular inputs
are the measured [bearing chart](../exchange/chart.json) and
[reciprocal detector responses](../watch/PATCH.md).

## 2b · A bound without synchronized stations

Assume one static description $ds^2=-N^2dt^2+h$ with positive
lapse, unit wall lapse and optical metric $h/N^2$. Fix a point
in each closed home patch across the preparations. Match their
local rates. No origin offset needs to transfer across experiments.
Assume the two rotations measure proper durations between the
named events with calibrated rates, including the first interval
from preparation. The motion may be accelerated or interrupted.

Let $d_i$ be the one-way optical distance for return $i$, $M$ an
upper bound on the lapse along the journeys and $t_i$ the measured
lower bound. For $M\le1.05$ each proper duration is in the tested
square $[0,2.1]^2$. For larger $M$ the claimed lower rate bound is
already met. For optical speed $v$ the two-way path length is at
least $2d_i$. Concavity gives

$$
 t_i\le\int_0^2 N\sqrt{1-v^2}\,dt\le2M\sqrt{1-d_i^2}.
$$

The [six edges](geometry.json) join 4 to 14 through 3, 2, 9,
18 and 13. This is a triangle inequality across station distances.
No single traveller visited them all. Writing $S=\sum d_i$ gives

$$
 \sum t_i^2\le4M^2(6-S^2/6),\qquad \sum t_i^2>23.998737 .
$$

With $M\le1$, summing the six individual distance bounds gives
$S<0.037274$. This conclusion needs no radar delay model.

**Add the radar hypothesis.** Assume a nondecreasing isotropic
optical distance $D$ with the triangle inequality. The two
measured radar bins at $\beta=144°$ and $\gamma=60°$ give
$D(\beta)-D(\gamma)>1-\delta$ if $\delta$ is the excess far
latency in wall periods. This step identifies first visibility
with the bin containing fastest travel plus latency. It assumes
reciprocity and matched offsets within the reciprocal calibrations.
The bearing assignments and clock calibration must transfer to
the hand tests. The [angular bound](FLOW.md) allows $10^{-12}$
Gram entry error. The smallest separation $\alpha$ across 4 and
14 exceeds $116.565°$ and hence $\beta-\gamma$. Consequently

$$
 S\ge D(\alpha)\ge D(\beta)-D(\gamma)>1-\delta.
$$

For common latency this forces $M>1.01415$ even if the intervening
stations have arbitrary clock offsets. For $M\le1$ it instead
forces $\delta>0.962726$. If $D$ is also concave with $D(0)=0$,
use the stronger factor $\alpha/(\beta-\gamma)$ from the
[angular calibration](FLOW.md). The two necessary bounds become
$M>1.02784$ and $\delta>0.97313$ respectively. [Lean](Budget.lean)
checks the six-term implication at the weaker rational bound
1.0141 and the latency implication. The path integral, identities
of the detector readings and static geometry are separate inputs.

**Do not combine incompatible hypotheses.** The [ordinary opposite
movements](FLOW.md) already exclude the common-latency radar
reading when relative offsets transfer and each moving load is
localized at each close. This six-return argument allows different
offsets between preparations. If all the stronger assumptions are
retained, a faster clock cannot fix the causal contradiction.

## Two returns to home 0

In a second retrospective comparison, only home 0 needs the same
placement across the two hand preparations. Use the same reference
at 0, the same optical hypotheses and the same radar calibration.
The hand first closes at 4 on 202612223 and at 15 on 202612278.
Both first reads are back at 0 on write two. On the second journey
the hand also passes through 6 on each leg. From the original
phase scans their total durations exceed 1.9997722 and 1.9999083
respectively, within the scanned domain.

The [chart check](fibre.py) verifies the two corner triples
(0,10,11) and (4,9,5). Their dot products match exactly the
pattern in the [two-patch inequality](../watch/PATCH.md) within
$10^{-12}$. Thus the angular distances $a,b$ of 4 and 15 from
the fixed origin sum to at least 58.2825°. The larger angle
counted twice plus the smaller exceeds 87.42°, greater than
$\beta-\gamma$. Let $d=D(a)$ and $e=D(b)$. By subdividing the
84° arc into three parts no longer than those three angles,
monotonicity and the triangle inequality imply

$$
 1-\delta < D(\beta)-D(\gamma)\le
 2\max(d,e)+\min(d,e).
$$

If $M\le1$, the [two separate bounds](fibre.json) on $d,e$
are 0.01509165 and 0.00957511. Thus $\delta>0.96024159$.

For common latency suppose instead $M\le1.060563$. Whenever
a distance exceeds 0.1, each leg uses at least 0.1 wall periods.
Neither proper duration then exceeds $1.9M<2.1$, inside the
original scan. Applying the clock inequality separately at
that maximum rate gives $d<0.333393$ and $e<0.333212$. A
distance at most 0.1 satisfies its bound without using the scan.
Twice the larger plus the smaller is below one. Consequently
**$M>1.060563$** ([Lean arithmetic](Budget.lean)). This argument
requires neither freely maximizing motion nor fitted offsets.
The other homes may lie anywhere in their respective patches.
It still requires transfer of the origin placement, angular and
clock scales, static metric and radar interpretation across trials.

## A consequence for gravity

On a regular connected compact static interior whose only boundary
is the unit-lapse wall, let $n=N^{-1}\partial_t$. For the usual
Ricci convention $\Delta_h N=N\,\mathrm{Ric}(n,n)$. Static Einstein
gravity gives

$$
 \Delta_h N=4\pi G N(\rho+\operatorname{tr}_h S_{\rm matter})
$$

when a cosmological term is included in the effective stress.
See [Guven and Ó Murchadha, section II, equations 1–4](https://arxiv.org/pdf/gr-qc/9903067#page=3).
If the source were everywhere nonnegative, multiply by
$(N-1)_+$ and integrate by parts. The boundary term vanishes and
the left side is $-\int_{N>1}|\nabla N|^2$. The positive part must
then vanish. Thus **under the common-latency and proper-clock
hypotheses**, negative timelike Ricci curvature is required
somewhere. In Einstein gravity the effective density plus the
sum of principal pressures must be negative there. This does
not imply negative mass density, a particular stress tensor,
expansion or a value of the gravitational coupling. Deriving this
sign in an actual observer description still requires a clock and
range calibration. No entropy and area balance is supplied.

A possible test is a frequency comparison between a stationary
interior emitter and a wall receiver. For identical stationary
standards with no other frequency shifts, the wall receives the
emitter's frequency multiplied by $N_{\rm emit}$. A model with
the stated common latency needs some position giving a factor
above 1.060563 using the two returns. A free response time of the electric detector is
a live alternative. Measuring that delay independently is essential.

## Can the earlier regular ball fit unsteered motion?

For this comparison alone, place stations at face centres and
require maximizing legs between closes in the [regular ball](../local_reply/BALL.md).
Take the nearer return 18 to 9 and back (202612387) and the more
distant one 0 to 15 and back (202612278). Their cosines are
$\sqrt5/3$ and $1/3$. The rate bound in that family is at most
1.04. For each trip allow any division $1+s,1-s$ of the two wall
periods, even if unrelated to the other trip.

Let $F(T)$ denote maximum proper duration on that route. Appending
wall waiting shows $F(T+u)\ge F(T)+u$ for positive $u$. Thus
$F(1)$ lies between the two leg readings and $2|s|$ cannot exceed
their measured spread. By the [angular comparison](../local_reply/ANGLES.md)

$$
 F_{\rm near}(1)-F_{\rm far}(1)\ge
 R^2\frac{(\sqrt5-1)/3}{\sinh(\sqrt8)/\sqrt8}.
$$

The separate leg intervals alone give $R<0.06385$. A tighter
estimate uses the totals. Both $T$ are above 0.99. With any
previous radius bound $r_0$ the slope of $F$ in the relevant
interval is bounded between 1 and

$$
 E_*=(1+4r_0^2)^2/\sqrt{1-(2r_0/0.99)^2}.
$$

Indeed along the maximizer $E=N/\sqrt{1-v^2}$ is constant, and
$F=\int N^2\,dt/E$ dominates the straight chord time. Shortening
the duration by $u$ on this same spatial path loses $Eu+O(u^2)$
by rescaling its time parameter. The remainder is uniform because
$N\ge1$ and $E$ is bounded, keeping the speed away from one.
Partitioning the time interval gives the stated upper slope
bound. Hence $F(1)$ differs from the mean of the two readings
by at most $(E_*-1)$ times their spread divided by four. Three
iterations give $R<0.020181$. This restricts that family's peak
rate to below 1.00163, incompatible with the common-latency
requirement above under the joint hypotheses.

**Resolution control.** Drop the radar range. At $R=10^{-5}$
and unit wall leg times, both flat space and the curved choice
$k=1$ put every maximizing duration between $\sqrt{1-4R^2}$
and $1+4R^2$. Each probability changes by at most twice the
angular generator norm per period times the sum of the duration
changes, below $3\times10^{-9}$. All 80 predicted thresholds
at unit durations are more than $10^{-8}$ inside their measured
brackets. Both descriptions fit those brackets. The tiny radius
is supplied for this control. It explains no independent range.

## Ideal sensitivity versus an actual measurement

For the 18 to 9 return the nominal Jacobian determinant exceeds
0.07 and every admissible point has maximum coordinate deviation
$r<0.0002$ from (1,1). For exact agreement with the theoretical
phase scan, [Taylor's bound](INVERSE.md) gives residuals at most
$4r^2$ in each component. All Jacobian entries have magnitude
below 1.5. Cramer's rule gives $0.07r\le12r^2$, hence $r=0$
([Lean](Budget.lean)). An ideal proper-clock interpretation
on this preparation would then require a lapse above one for
**any** nonzero station distance even without radar. Finite
sign brackets give only the distance bounds above.
