# Can the recorded clock run inside the proposed expanding world?

**2b · A bound from three records and a return.** Pick one
event P on home 0's history. Suppose a second home has two
records spacelike to P, then can still reach home 0. In the
expanding de Sitter chart about 0 the second home must age by
**less than twice the de Sitter radius in light travel time**
between those records. It may accelerate, turn or change speed.
We need no rate for home 0 and no synchronization.

**2a · Comparison with the recorded signs.** In four complete
Loom settlements 902 hand readings over two or more local
cycles test this prediction even under the wider order below.
207 were plus. The longer spans disagree with identifying
the hand's modular parameter directly with that of the
optical clock. This result requires that the missing comparisons
really indicate spacelike separation and that the calibrated
transport describes the analyser. The small control panel
without calculated transport is inconclusive.

**What this decides.** A direct identification of the three
ingredients, order, clock and geometry, fails this test.
A journal can omit physically allowed comparisons. A hand
may accumulate a different phase per unit of proper time.
[The consent operation](CONSENT_ORDER.md) shows exactly
how a different reading of causal paths can remove the
conflict. Both flat and expanding charts then fit the
completed version order and the hand calibration.

[Plan in stages](SHUTTER_PLAN.md) · [Hand addresses and tests](moving_hand.json)
· [Reader](moving_hand.py) · [Lean proof](MovingHand.lean)
· [Independent checks](test_moving_hand.py) · [Related experiment using local signals](SHUTTER.md)

## A record that both receivers can inspect

**1 · Same repair and memory.** Use the four 320-home
[settlements](manifest.json) of Loom. Receivers 0 and 319
check the same active journals. Match the two ends of every
appointment and rebuild the commitment chain from its bytes.
No private simulator trajectory, new preparation or alteration
of the repair enters. Seal and delivery steps have no duration
in this test.

On L2-6093, take P to be home 0's version 15. Home 222
reset at 12 and recorded a new trigger at 19. Its hand
was read **minus at 223** at the end of this span.
Both endpoints at 222 are incomparable with P even under
the wider order, with two extra versions allowed. There is
a chain from the second endpoint to home 0 at 25. The hand
can move on its last write. The phase accumulated at the
origin is what the model of the analyser tests. The event
at 223 supplies the sign. The interval being timed belongs
to 222.

The [sign table](moving_hand.json) under `contacts2` gives,
in order, the origin, first and last origin labels, sign
receiver, label of P, later comparison label at 0, whether
the hand stayed and whether the sign was plus.

## Two readings of the shared order

Use only consecutive active versions, conditional on admission
of the active history. In the first order every commitment
imports its own and its three neighbours' preceding roots.
In the second, keep those parents and allow two further kinds
of dependence in one write.

* At each appointment combine the sets of preceding versions
  that can influence its two ends. Carry them forward in each
  home's recorded appointment order.
* Let every holder of a corner report import the preceding
  version of every other holder at that corner.

Take transitive closure. [Both computations](order_rate.py)
use only the local contact lists and authenticated incidence.
The order of independent services does not change the answer.
The second relation enlarges the first. Neither is an assertion
that every permitted dependency transmitted a detectable bit.
Global consent, additional physical channels or access to
unrecorded events could change the physical order.

Write \(d_{AB}\) for the smallest number of version transitions
from A to B. For a hand reset at i and triggered at j on B,
choose an integer k on A = 0 with
\[
 j-d_{AB}+1+b\ \le k\le\ i+d_{BA}-1-b,\qquad k\ge1 .
\]
Use the midpoint rounded down after imposing the lower bound.
Both B records are then incomparable to P at k, even after
allowing b additional versions of reach on either side.
Require the chain to A at \(j+d_{BA}\) to complete by the stop.
Use \(b=0,1,2\). A physical interpretation only needs the
two specified absences and the later positive comparison.
No optical speed is assigned to a journal reference.

## A proper duration bound for moving observers

Use the expanding flat chart of the [spacetime paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2010)
with light speed one. Normalize the remaining conformal time m
at P to one by scaling the spatial labels by the same constant.
Write \(r=|y|\) relative to 0. The metric is
\(R^2(-dm^2+|dy|^2)/m^2\). Put
\(U=m+r,\ V=m-r\). Along a future causal curve both decrease
or stay constant. Spacelike separation from P implies
\(V<1<U\). A finite return to the central worldline implies
\(V>0\) at the last event. Consequently \(U>1\) and \(0<V<1\)
throughout the span. In particular the radial coordinate stays
away from zero.

For an arbitrary increasing path parameter let
\(a=-U'\), \(b=-V'\), \(p=\tau'/R\). Angular motion can
only decrease proper time. Thus
\[
  (p(U+V))^2\le 4ab,\qquad
  p\le \frac{2\sqrt{ab}}U\le \frac a{U^2}+b
     =\left(\frac1U-V\right)' .
\]
The potential \(1/U-V\) is strictly between −1 and 1.
Integrating proves \(\Delta\tau/R<2\). The Lean theorem
`duration` proves this implication for differentiable spans
from the metric inequality and endpoints. The potential
bound adds over pieces. The physical interpretation of the
records is a hypothesis.

The same reasoning permits an approximate metric with
the **same null cones** and conformal scale at most
\((1+\epsilon)R/m\) along the span. Then the bound is
\(2(1+\epsilon)\). This extension does not cover arbitrary
changes to the light cones or a receiver outside the chart.

## Use the hands, without a common tick assumption

Use the [Loom hand analyser](CLOCK_FIT.md), [modular algebra](MODULAR_CLOCK.md)
and the paper's proposed matching of the proper and current
clocks. With reference odds three, let \(\phi\) be the
unwrapped positive accumulated phase. Write
\[
 \Delta\tau/R=2\pi f\phi/\log 3 .
\]
On comoving paths the paper gives this relation with
\(f=1\) if the two modular parameters agree. For moving
homes we test that same conversion as an additional clock
hypothesis. Thus each
selected sign must arise from a phase below
\(\log(3)/(\pi f)\), just 0.34970 radians at one. There
is no need for a constant rate within a span or even the
same rate on successive spans. A further positive winding
cannot help with an upper bound below a full turn.

Condition on the measured comparison differences and load
words. They determine resets, which hands cross, admission
and the settings for this test. For every observed sign,
the calibrated probability as a function of the phase is
\(a+\Re(c e^{-i\phi})\). Give each reading its own most
favourable phase on the allowed arc, including both endpoints
and the maximum at the argument of c when present. The
alternative uses the frozen L1 phase of 0.525344 radians
per origin write. Sum the log probability of the actual
sign under that forecast minus the log maximum. Call the
result L. The sign instrument uses independent fresh draws
conditional on the settings. The product of maximum
probabilities dominates the likelihood of every allowed
phase sequence. Hence \(\exp L\) has expectation at most
one under the hypothesis. For this specified test a tail
bound is \(\min(1,\exp(-L))\).

[Scores](moving_hand.json) use completed reset spans starting
at version 1 or later through 52 or earlier stop. The last
column lets even the direction of phase accumulation differ
by span. All panels use the same four histories.

| Order and extra reach | All signs | L | Spans of at least two cycles | L | L with either phase direction on longer spans |
|---|---:|---:|---:|---:|---:|
| Parent references, 0 | 5,370 | 164.24 | 2,324 | 287.70 | 180.76 |
| Contacts and loops, 0 | 4,675 | 71.54 | 1,628 | 194.67 | 126.21 |
| Contacts and loops, 1 | 4,044 | 36.52 | 1,277 | 150.33 | 100.01 |
| Contacts and loops, 2 | 3,178 | −17.32 | 902 | 80.00 | 52.29 |

The all-sign result in the last row is inconclusive. Each
extra sign gets its own best probability, so adding many
short spans can reduce L. For the 902 longer spans the
separate L values are 16.94, 11.83, 24.70 and 26.54.
Only nine longer spans survive when we require no computed
link transport. They give L = 0.42. The longer-span conclusion here depends on the calculated
transport as well as the analyser calibration.

Inverting the same longer-span test at 5% yields
\(f/(1+\epsilon)<0.468\), or below 0.657 with either
orientation. These are upper limits conditional on the
specified geometry and assignment of events. They do not
measure the conversion. The histories have been examined
before. The bounds are for fixed comparisons with overlapping
controls, without correction for the wider search over readers.

## A sharper bound, derived after that comparison

Use a second duration function on precisely the same region.
Put \(Z=(U+2-V)/(U+V)\), so \(1<Z<3\). Then

\[
 Z'=\frac{2[a(1-V)+b(U+1)]}{(U+V)^2},\qquad
 Z^2-1=\frac{4(1-V)(U+1)}{(U+V)^2}.
\]

The arithmetic and geometric mean inequality gives
\(Z'\ge p\sqrt{Z^2-1}\). Thus \(\operatorname{arcosh}Z\)
increases at least as fast as the clock in units of R.
The [Lean implication](MovingHand.lean) named
`tighter_duration` gives

\[
  \Delta\tau/R < \operatorname{arcosh}3 = 1.762747\ldots .
\]

The constant cannot be reduced under these path conditions
alone. Take a radial path \(U=1/x,\ V=(1-x)/(1+x)\) on
\(0<x<1\). The inequality is saturated pointwise.
Any closed subinterval has spacelike endpoints relative to P
and permits a return. Taking the endpoints towards 0 and 1
gives the claimed supremum. An [independent numerical integral](test_moving_hand.py)
checks that limit and compares 80 other paths. The same
conformal allowance multiplies this bound by \(1+\epsilon\).

At direct matching the phase cap falls to 0.308216 radians.
Recompute the widest order with two extra versions. These
are overlapping comparisons, made after seeing the first scores.

| Hand readings | Count | L at bound 2 | L at the tighter bound | Tighter L with either direction |
|---|---:|---:|---:|---:|
| All | 3,178 | −17.32 | 8.00 | −86.14 |
| Two cycles or more | 902 | 80.00 | 89.21 | 64.38 |
| All without calculated transport | 89 | −4.87 | −4.19 | −7.28 |
| Two cycles or more without calculated transport | 9 | 0.42 | 0.48 | 0.38 |

The full calibrated set now has a fixed-test tail bound
of 0.000337 with positive orientation. The four L values
are 4.85, −7.02, 5.73 and 4.44. With at least two cycles
they are 19.32, 13.73, 27.16 and 29.01. The corresponding
longer-span upper limit on \(f/(1+\epsilon)\) becomes 0.413,
or 0.579 with either orientation. Keeping every span gives
0.975 with positive orientation and no exclusion of one
if each sign may use either direction. These bounds include
a small numerical margin in L. Statistical calculations use
floating point. The formal proof covers the duration inequality.

## If the clock is right, how many comparisons must be missing?

Keep direct matching in the exact chart. Retain every
positive path of the wider order, including the return.
Allow any number of other causal pairs. Take the same
902 longer spans. There are 485 origins when counting
a home on different spheres separately.

Consider a span at B with elapsed time at least
\(R\operatorname{arcosh}3\). For **each** k in the
incomparable interval at home 0, the duration proof requires
at least one extra relation

\[
 B_i\longrightarrow 0_k\qquad\text{or}\qquad
 0_k\longrightarrow B_j .
\]

Indeed, if neither holds, transitivity along B excludes
the reverse relations as well. Both endpoints would be
spacelike to the same P, contrary to the bound. These
possible directed pairs are distinct across spans. Each
start label at a home occurs once, each end label occurs
once, and a shared endpoint contributes opposite directions
to the two lists. Count ordered event pairs in the causal
closure. One new transmission could account for many pairs.

For each sign compute the log gain from allowing the full
phase circle in place of the short arc. Give the proposed
geometry the most helpful omissions after seeing the signs.
Charge one per span, one per distinct origin with all its
signs released together, or the number of eligible k values
per span. In the last case consider the interior with the
two-version margin and the full interval separately. Sort
by log gain per unit of cost. Allow a fraction of the last
gain at proportional cost. This upper bounds every legal
choice under the budget, even those possible in different
geometries. Subtract that gain from L. The likelihood bound
above still applies because the relaxed denominator dominates
the probability of each observed word under every such model.

| Minimum required across the four histories | Positive phase | Either orientation per span |
|---|---:|---:|
| Spans exceeding the duration limit | 40 | 27 |
| Origins carrying such spans | 27 | 19 |
| Additional directed pairs in the interior, 2,798 central labels counted across spans | 90 | 57 |
| Additional directed pairs over the full intervals, 6,183 central labels counted across spans | 249 | 163 |

Each number is a lower confidence limit. For the table use
a threshold of \(\log(160)\), giving 5% total error across
the eight pooled tests for this fixed design. Monotonicity
in each budget permits inversion at the true cost. This
adjustment does not cover earlier exploration of the archive.
The interior counts are included in the full counts. No
specific missing pair has been detected. A proposed chart
can now be checked against these required counts or tested
on the actual predicted signs.

[Calculation](missing_pairs.py) · [Bounds including separate runs](missing_pairs.json)
· [Independent pair enumeration and integer optimization](test_missing_pairs.py)

## What if the endpoints are comoving?

A separate [comparison](order_rate.json) needs steady periods
at the sender A and fixed comoving positions for A and B.
Write \(\gamma\) for A's period divided by R. Put
\(l=d_{AB}, k=d_{BA}, D=l+k\) with both l and k at least
\(2+b\) and \(D+1<T\), where T is the last active version.
Take these two triples in the order A, B, A.

| Triple | First A | B | Second A | Comparison |
|---|---:|---:|---:|---|
| Early | 1 | \(l-b\) | \(D-1-2b\) | Each adjacent pair spacelike |
| Late | \(T-D\) | \(T-k\) | \(T\) | Both legs causal |

Normalize remaining conformal time to one at A's first
record. The early difference between A's two conformal
times is less than twice the separation r. The late
difference is at least twice r. This eliminates B's
clock, as in `two_windows` in the proof.

\[
 1-e^{-\gamma(D-2-2b)} < 2r \le
 e^{-\gamma(T-D-1)}(1-e^{-\gamma D}).
\]

The ratio of the two outer terms increases strictly with
positive \(\gamma\). For the ratio of the differences this
follows by differentiating their logarithms and using that
\(x/(e^{\gamma x}-1)\) decreases with x. Solve equality
and take the lowest upper limit per A using the order alone.

On L2-6093 the parents give A = 0, B = 208, triples
(1, 23, 45) and (119, 142, 165), hence \(\gamma<0.000374\).
With contacts, loops and two extra versions, B = 160
with (1, 5, 9) and (151, 158, 165) gives \(\gamma<0.003659\).
All 320 origins qualify on every settlement. The weakest
limits on each sphere, rounded up, are 0.004021, 0.008150,
0.011267 and 0.018813.

Allow each sender its own constant phase up to its limit
times \(\log 3/(2\pi f)\). Bound its sign likelihood over
the permitted interval with the 7,200 cells and derivative
remainder in [the clock fit](CLOCK_FIT.md). This includes
the preparation span assuming the same period from opening.
The [calculation](delivery_rate.py) floors tail bounds at
\(\exp(-700)\) for numerical reporting. A single common
phase fitted to all signs gives the outer interval
[0.51705, 0.53277] radians. The following test allows
different rates at each home and on each settlement.

| Signs through 52 or stop | Signs | Distinct origins counting each run separately | L at one | L omitting L2-6093 | 5% upper limit on f |
|---|---:|---:|---:|---:|---:|
| Calibrated | 7,425 | 1,230 | 806.26 | 624.52 | 0.005850 |
| First write or hand stayed | 747 | 663 | 37.50 | 25.13 | 0.008940 |

Even the second set, which needs no evolved links, conflicts
with direct matching here. This stronger inference depends
on comoving sites and steady rates. It cannot be transferred
to the arbitrary-motion case.

## What breaks the inference?

* **Drop spacelike separation.** For any finite set of
  versions and any positive rate, put all sites in a small
  comoving region with diameter less than the smallest
  conformal step. Give equal labels equal times in this
  example only. Every forward dependency remains causal.
  Extra timelike pairs appear. An observer who sees only
  actual references cannot rule out that possibility by
  checking positive references alone.
* **Drop the return.** A comoving home at radius 2 stays
  spacelike to P for all remaining times \(0<m\le1\).
  It can accumulate arbitrarily much proper time there.
* **Change the conversion.** Lowering f sufficiently passes
  this necessary timing comparison. It supplies neither an
  independent clock measurement nor a chart fitting every pair.

A next test needs a local choice with a measured time of
release and a detector independently shown to respond once
the choice can reach it. [The loop controls](SHUTTER.md)
test part of that claim. A second requirement is a conversion
measured independently of the desired radius. These records
alone leave both the dimension and gravitational response open.
