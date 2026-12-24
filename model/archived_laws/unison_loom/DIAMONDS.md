# Can a count of shared records measure four-volume?

**2b · On these settlements a uniform count fails the
prediction at a second scale.** A clock fitted from the first
two counts predicts 1,993 records in a longer interval.
The observers find 3,596 on average. Counting all consent
paths instead gives a promising pair fraction but excludes
a configuration of three events that the same model predicts.
The [minimum spatial dimension](DIMENSION.md) needs neither
a volume measure nor a clock calibration.

[Staged plan](DIAMOND_PLAN.md) · [Counts](diamonds.json)
· [Continuum forecasts](diamond_geometry.json) · [Clock test](diamond_clock.json)
· [An alternative without a volume assumption](DIAMOND_SKY.md)

## 1 · Which events are between two of mine?

In each of the [four L2 deliveries](manifest.json), receivers
0 and 319 can check the active ancestry. At each of 320 homes
choose the first local commitment and the one 8, 16 or 32
labels later. Count distinct commitments strictly between
them in the parent order. Include silent writes. A version
gap counts labels. No physical duration is inferred yet.
Home 0 gets 93, 571 and 3,464 events. These numbers repeat
because the same import rule persists across settlements.

Let \(d(i,j)\) be the minimum import lag with self lag one.
In an interval of k gaps from i to j there are
\(\sum_x [k-d(i,x)-d(x,j)+1]_+\) internal events.
For each such event let b and a count its predecessors and
successors inside the interval. The [reader](diamonds.py)
counts comparable pairs \(C_2=\sum b\), chains of three
\(C_3=\sum ab\), and triples with just one comparable pair

\[
 E=(N-2)C_2-2\sum\left[\binom b2+\binom a2\right]+C_3.
\]

A triple with two pairs contributes twice to the first term
and once to the sum. A chain contributes three times, twice
and once respectively. Divide by the number of unordered
pairs or triples and average the fractions over centres.

| Gaps | Mean N | Ordered pair | Chain of three | Just one pair |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 96.06 | 0.31509 | 0.05490 | 0.36466 |
| 16 | 595.88 | 0.29253 | 0.04489 | 0.34400 |
| 32 | 3,596.31 | 0.32780 | 0.05228 | 0.34121 |

At 32 gaps removing ties at first arrival gives 0.26781
ordered pairs. Adding possible contact and loop paths gives
0.73366. Counting only sign detections inside the parent
diamond on L2-6093 gives 0.36179 from label 1 and 0.40865
from label 33. The archive includes shorter L1 checks and
every available repeat. The [tests](test_diamonds.py)
propagate sets and enumerate comparisons at selected homes.

## 2b · What would uniform volume predict?

The [OPH ordering calculation](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L566)
gives [8/35 and 1/10](../../../Lean/Geometry/OrderingFractionFourDimensional.lean)
for flat three and four dimensional spacetime diamonds.
The [count clock theorem](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L603)
and [its Lean implementation](../../../Lean/Time/SourceCountClock.lean)
use a population approaching the required volume ratios.
That approximation would have to be established for Loom.
For curved diamonds see [Roy, Sinha and Surya](https://arxiv.org/abs/1212.0631)
on chain counts and [Gibbons and Solodukhin](https://arxiv.org/abs/0706.0603)
on large de Sitter diamonds. Here the intervals can exceed a
curvature radius, so we integrate over the full diamond.

Take the tips on a geodesic T apart in units with light
speed and curvature radius one. Use spacetime dimension d,
unit spatial ball volume \(b_{d-1}\) and curvature K equal
to +1, 0 or −1. Set \(h_K(x)=\tanh x,x,\tan x\)
and \(S_K(x)=\sinh x,x,\sin x\) respectively. For K negative
restrict T below \(\pi\). Static slices have radial limit
\(h_K\) of the time to the nearer tip. Thus

\[
 V(T)=2b_{d-1}\int_0^{T/2}h_K(x)^{d-1}dx .
\]

Equivalently use proper separation u from the first tip
and rapidity \(\xi\). The other tip's cone imposes

\[
 \cosh\xi-1\le\frac{2 S_K((T-u)/2)^2}{S_K(T)S_K(u)},\quad
 dV=\Omega_{d-2} S_K(u)^{d-1}\sinh^{d-2}\xi\,d\xi\,du ,
\]

where \(\Omega\) is unit sphere area. Integrate over the
last event of a chain. With \(J_0=1\), set
\(J_k(T)=\int J_{k-1}(u)dV\). For k independent uniform
points the probability of a chain is \(p_k=k!J_k/V^k\).
The one-pair probability is
\(3p_2-12\int V(u)^2dV/V^3+p_3\) by the same counting
identity. The [quadrature](diamond_geometry.py) is checked
against [independent static coordinates](test_diamonds.py),
including negative curvature and long intervals.

Fix the density with the first count. For the fitted rows
choose a constant proper period to match the second count.
Predict the third and all pair fractions. The curvature
sign follows the first doubling relative to the flat ratio.
The direct clock uses the [frozen hand calibration](MODULAR_CLOCK.md).

| Reading | Period in radius units | N at 32 | Ordered fraction at 32 |
| --- | ---: | ---: | ---: |
| Observed | Unknown | 3,596 | 0.3278 |
| Flat 3+1 | Scale free | 24,592 | 0.1000 |
| Fitted de Sitter 2+1 | 0.12966 | 2,529 | 0.4314 |
| Fitted de Sitter 3+1 | 0.24108 | 1,993 | 0.5290 |
| Direct de Sitter 3+1 | 3.00455 | 416 | 0.9616 |

**A misleading match.** Full [consent](CONSENT_ORDER.md)
gives 0.96784 at 32. Incomparability then means equality
of layer. Two events incomparable to a third are incomparable
to one another by [`layered`](Diamond.lean). No triple
has exactly one comparable pair under any positive weights.
Yet at eight gaps direct 3+1 predicts 0.027452 for this
event. Conditional on 2,240 independent uniform points,
the chance of none is at most
\((1-0.027452)^{\lfloor2240/3\rfloor}<10^{-9}\)
using only disjoint triples. This probability concerns that
sampling hypothesis alone. The Loom populations are structured.

## 2a · A duration bound even for a moving home

Keep the hypothesis that the observed pair fraction is
within \(\epsilon\) of a uniform 3+1 de Sitter diamond.
Allow the observer to move between the tips. Its duration
in radius units cannot exceed their geodesic separation T.
The normalized volume satisfies

\[
 Z=V/(4\pi/3)=2\log\cosh(T/2)-\tanh^2(T/2)
 \ge T-(1+2\log2).
\]

In the tips' static chart put \(q_x=\sqrt{1-|x|^2}\).
A second point at y can be spacelike to a first at x
only within a time window of length twice the optical
distance \(D=\operatorname{arcosh}((1-x\cdot y)/(q_xq_y))\).
Integrate y over the whole unit ball to bound the window
from above. On any slice, x is uniform in a concentric
ball of radius at most one. Use
\(\operatorname{arcosh}z\le\log(2z)\).
The mean of \(\log(1-x\cdot y)\) is at most zero by
isotropy and concavity. The mean of \(-\log q\) is
bounded by the unit ball average \(4/3-\log2\), obtained
by integrating against \(3r^2dr\). Thus the mean distance
is at most \(8/3-\log2\). For observed fraction p the
[algebraic bound](Diamond.lean) in `clock` gives

\[
 T\le 1+2\log2+\frac{2(8/3-\log2)}{1-p-\epsilon}
 \quad (p+\epsilon<1).
\]

The geometry and volume estimate are analytic inputs to
the Lean implication. No uniformity follows from settlement.

## How to test a whole range of clocks

Use only sign intervals whose reset and trigger both lie
within local labels 1 to 33. At one origin these intervals
are disjoint. Use the same settings, known link evolution
and phase response as the [hand measurement](CLOCK_FIT.md).
On the supplied reference, direct modular matching converts
a duration bound B to total phase \(\log(3)B/(2\pi)\).

For each sign let p be its plus probability under the
frozen L1 calibration. Project p onto the allowed interval
of plus probabilities to get q. Allow the entire phase
budget at every sign, conservatively. Multiply by p/q on
plus and by \((1-p)/(1-q)\) on minus. At true probability
r in that interval the expected factor minus one is

\[
 \frac{(r-q)(p-q)}{q(1-q)}\le0 .
\]

This prediction is made from settings alone. The product
has expectation at most one given the settings under the
tested sign law, with conditional independence or a valid
conditional bound at each step. The transport and trigger
history does not depend on earlier signs. An account that
uses the realized sign to choose its own phase has no such
guarantee. The comparisons are exploratory and reuse
records. No discovery probability across searches follows.

At the largest 32-gap parent fraction 0.335139, the
[clock calculation](diamond_clock.py) gives the following
[results](diamond_clock.json) on 4,941 signs. The constant
column gives the minimum log likelihood lost against L1
by any common constant increment under the cap. The other
columns give log products with arbitrary allowed increments.

| Fraction tolerance | Duration cap | Constant loss | Forward phase | Either direction |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 8.323 | 553.98 | 104.52 | 27.95 |
| 0.10 | 9.374 | 545.91 | 85.46 | 16.85 |
| 0.25 | 11.900 | 532.86 | 47.82 | 3.95 |

The common phase has a 95% outer interval of 0.51356
to 0.54324 radians per gap under the stationary analyser.
Using only the 111 local signs leaves the full circle
possible. Maximizing over allocations after reading the
signs is also inconclusive. The archive includes shorter
per-sign reference allowances with a correction bounding
the joint expected product over allowed allocations.
The [tests](test_diamond_clock.py) check the sign ranges
and repeat the constant calculation on a finer grid.

The discrepancy tests direct modular conversion together
with a volume interpretation of parent ancestry. The
[paired clock test](DIAMOND_SKY.md#how-fast-can-two-comoving-clocks-run)
drops the volume assumption and requires comoving homes.
Neither establishes a physical standard of volume for
these measurements. An independently timed return that
also changes a detector reading would test whether the
same order measures propagation and duration.
