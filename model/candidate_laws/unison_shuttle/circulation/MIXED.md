# Can changing the spatial metric explain the loop response?

**A positive magnetic quadratic form misses a measured
feature of the longer L3 history under the trace calibration.**
On at least 457 of 4,388 writes the evidence supports both a
positive and a negative second variation at the same time.
The test does not tell the observer which writes. The shorter
[repeat](L3.md#what-repeated-on-a-fresh-sphere) leaves both
signs together unresolved. This is an exploratory finding on
one history.

[Sign design](SIGN_PLAN.md) · [Combined comparison](MIXED_PLAN.md)
· [Measurements](mixed.json) · [Reader](mixed.py)
· [Other receiver](audit_sign.py) · [Proof](Curvature.lean)

## 1 · What the observer can measure

Use the [sealed survey](L3.md) at receiver 0 on L3-717002.
Every active origin label is a reference interval of
$\pi/(6\log 3)$. The [calibrated loop derivative](SLOPE.md)
$k$ lies in $[-1,1]$. Each of 642 corners supplies a noisy
estimate $y$ of $k$ from two real trace readings. Condition
on the path and feedback. The loop errors do not steer
the path. Under the instrument model the remaining errors
are independent Gaussian with variance $v=97/300$.

The calibrated trace potential is a separate assumption.
Its predicted second derivative under a central displacement
is $k/m$ for a ring with $m$ edges. The observer measures the
inputs to that implication. The observer never deforms a
settled record or reads the ideal matrix from the simulator.

## 2a · How to detect both signs on the same write

Call a label mixed if its true sum of slopes exceeds 1 and
at least one true slope is below $-1/500$. For $X=y+1/500$ use

$$
H=e^{v/2}\sin X-\tfrac12(e^{2v}\sin(2X-0.6)+\sin(0.6)).
$$

Its expectation is $\sin u\,[1-\cos(u-0.6)]$ for $u=k+1/500$.
This follows by averaging the sines over the Gaussian error.
The expectation is nonnegative on $[0,1.002]$. Define

$$
G_t=\prod_i(1-0.025H_{ti}), \qquad
P_t=\exp\left(\frac{\sum_i y_{ti}-1}{\sqrt{642v}}-\tfrac12\right).
$$

All factors of $G_t$ are positive. If every $k$ on the write
is at least $-1/500$, $G_t$ has expectation at most one.
If the true sum is at most one, $P_t$ has expectation at
most one by the Gaussian exponential moment. On any label
outside the mixed set at least one inequality holds. Thus
$D_t=\min(G_t,P_t)$ has expectation at most one there.
The two tests can use the very same readings.

Conditional on the noiseless signals, the set of labels outside
the mixed set is fixed. The product of $D_t$ over that set has
expectation at most one by independence across writes. Markov's
inequality bounds its log by $c=\log(588/10^{-6})=20.19224$
rounded up, apart from a tail of size $10^{-6}/588$ for this
fixed choice. The allowance covers the 588 sign comparisons
with this combination rule. The rule was chosen after earlier
tests on this history. This allowance cannot cover unconstrained
model search.

* Cap each log contribution above at 1. The sum is 232.843.
  If $M$ labels are mixed, this sum cannot exceed $c+M$ on
  the stated event. This gives at least 213.
* A sharper consequence of the same event uses the uncapped
  log scores. For any $M$, drop the largest $M$. At the true
  count the remaining sum is at most the sum on the actual
  complementary set. Dropping 456 leaves 20.19752, still too
  large. Dropping 457 leaves 19.85459. This refinement was
  derived after the capped comparison. It gives **at least
  457 distinct labels**. No label is identified individually.

### What the other tests could resolve

| Comparison | Reading on this history |
|---|---|
| [Neighbour selection](NEIGHBOR_PLAN.md) and [moments](neighbor.json) | Select the 16 lowest and highest corners using each corner's two adjacent readings. On even writes the respective means are 0.046 and 0.319. Shift the selected addresses by 321 and the means become 0.170 and 0.177. No panel forces a negative slope by moments alone. |
| [Distributional sign test](sign.json) | At least 4,713 corner readings with slope below −1/500. The 16 lowest selections imply at least 29 even and 34 odd labels with such a corner. These are lower limits on the same history. |
| [Separate positive limits](BOTH_PLAN.md) and [scores](both.json) | These certify positive pairs on 3,323 writes. Discarding favourable evidence wherever the positive test lacks resolution leaves no joint detection. |
| [Two powers](POWER_PLAN.md) and [scores](power.json) | None of fifteen panels resolves coexistence using the spatial mean square and the root mean square of the spatial mean. |

Each selection uses only opposite parity readings and tests
one parity at a time. The full 457 bound uses every site with
no selection. [Sensitivity checks](test_sign.py) distinguish
a constructed alternating-sign example from an example with
both signs at once. Those examples check a statistic only.

## 2b · A quantitative obstruction to a spatial explanation

On a mixed write two slopes are positive since no single
slope exceeds 1. The delivered corner graph is connected.
A unit central variation on an oriented path gives a difference
of the endpoint coordinates. Hence every zero-sum displacement
is possible as a sum of paths, using the consistent orientation
of the sphere. Reversing a stored sign disappears on squaring.
Between the two positive corners the second variation is positive.

For the corner with $k<-1/500$, take a direction $d$ equal to
641 there and −1 elsewhere. There are twelve rings of degree
five and 630 of degree six. Apply the [finite inequality](Curvature.lean)
to the predicted magnetic potential $V$.

$$
V''[d,d]=\sum_i k_i d_i^2/m_i
<641/5-641^2/3000
=-\frac{41}{1926000}\sum_i d_i^2 .
$$

The Lean proof checks the trace derivative, the zero sum and
the gap to **any nonnegative second variation** in these
coordinates. The statistical premise and connected incidence
are separate checks. Only an arbitrarily small multiple of
the direction is required. No finite kick of 641 units occurs.

This excludes exact matching by pulling back a positive
quadratic magnetic energy through an affine field map at
each cut. For example a positive spatial metric with any
number of radial cells gives a nonnegative squared norm
on every linearly lifted variation. Changing that metric
or a positive scale factor on every write preserves this
property. Even minimizing a jointly convex cost over free
interior variables with affine constraints preserves convexity.
Interpolating two admissible minimizers gives an admissible
trial field at their midpoint with cost at most the average.

This restriction applies if the spatial description must
reproduce the **calibrated central variation**. A nonlinear
field map, compact interactions, memory, or keeping only
coarse modes can change that question. The [smooth mode test](SMOOTH.md) checks
a restricted set of variations after time averaging. It
also supplies no evidence of a negative total energy,
growth under free evolution, or curvature of spacetime.
A magnetic response cannot calibrate [gravity](VOLUME.md)
without the missing stress and optical comparisons.
