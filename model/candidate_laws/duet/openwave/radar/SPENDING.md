# Weighing the clock on the same visit

**Observer 2 can measure the score gap in units of the half it
actually pays.** The lottery selects a payment direction after the
traveller arrives. The next ready rate at 2 is 0.865220 after
spending and 0.838600 when the reverse offer is blocked. Their
log ratio calibrates the [two internal rates](ONE_TICK.md)
at a separation of one work unit. No sharp initial hand is needed.

[Native branches and free probabilities](spending.py) · [Results](spending.json)
· [Signed pair work in another preparation](../PAIR_ENERGY.md)

## 2a · The comparison

Use the [single spare, one triplet](MEMORY.md) at home 2 with the
first departure 0→1. After one direct trip 1→5→1, require the next
payment 1→2. This is also the prefix of the short phase measurement.
Keep every prior wait. On 2's next question select reserve comparisons
where both participants approve. Group these by the offered direction.

* If 2 is the donor, the other home receives the spare. The price
  label at 2 drops from seven halves to six.
* If the other home is the donor, the offer is empty. Its price
  was already at the floor. The price at 2 remains seven halves.

Now read 2's answer to its very next question of **any** kind.
A partner's wait still counts if 2 is ready. Do not condition on
the later payment route. These are conditional readings in the
unsteered lottery, distinct from selecting a face question in the
phase test.

| Earlier direct trips via 5 | Chance of each group given arrival | Paid, next ready | Blocked, next ready |
|---:|---:|---:|---:|
| 0 | .029752 | .865277 | .838655 |
| 1 | .029750 | .865220 | .838600 |
| 2 | .029749 | .865191 | .838571 |
| 3 | .029748 | .865173 | .838554 |

## 1 · Why the calibration survives arbitrary earlier answers

Given any history ending at this arrival, all neighbours are at
the floor. There are six directed slots in either group among 165
local questions. The readiness measurements precede the transfer.
They have identical effects in both directions. Even after requiring
both approvals, the two groups have the same distribution of earlier
histories and of hand scores. The reserve comparison moves no hand.
No intervening question away from 2 changes its price or hand.
For a given score $g$, the ready chance is $\exp[\beta(g-Q)]$.
Thus for **each** approved pair and after averaging,

$$
 r_{\rm paid}=e^{\beta/2}\,r_{\rm blocked},\qquad
 \widehat\beta=2\log(r_{\rm paid}/r_{\rm blocked})=0.0625.
$$

The same formula holds for arbitrary score mixtures and coherences.
It uses the ratio of the next marginal rates. The checker also
replays both directions on all three contacts with two sharp lower
hands, a coherent superposition and an upper hand. On a repeat
shared question with no intervening operation at either home,
partner readiness loses exactly the factor gained at 2. Counting
**joint** readiness instead gives zero log shift. An upper hand
alone still gives the price slope even though it lacks a relative beat.

The [short inference](ONE_TICK.md#the-short-inversion) returns
$p,q$ and the phase magnitude without a price slope. Therefore

$$
 \Delta g=\log(q/p)/\widehat\beta=1,\qquad
 |\theta|/\Delta g=0.0625\quad\text{radians per ready tick per work unit}.
$$

The normalized work scale comes from the actual transfer. The
identification of the score gap uses the exponential response law.
The 384-bit check encloses the slope on all four free prefixes.
The direct replay independently checks the instrument branches.
These are finite predictions. The same trials need not meet the
different conditioning requirements of the two readers.

## Resolution and scope

The next-answer difference is at least
$e^{-7/32}(e^{1/32}-1)>0.0255$ for any triplet arriving at that price.
As a conservative design calculation, take 80,000 independent
qualifying visits per group. Hoeffding's bound and a union bound
give simultaneous 99% intervals of half-width
$\sqrt{\log(400)/(2\cdot80000)}<0.00612$. Four times this width
is below the predicted difference. Even allowing the sample means
to move towards one another by a full half-width, these intervals
separate. No such run is claimed. This resolution would test the
price response alone. The phase inversion needs much finer readings.

**2b · What is being weighed?** This comparison calibrates an
internal response with spendable reserve on a stationary hand.
It does not determine the inertia of the moving half. The
[rest-frequency theorem](../../../../../Lean/Geometry/InternalClockRestFrequency.lean#L427)
and the [particle identification](../../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L1395)
still require the relevant rest frame and mass identification.
For OW-02 and OW-03 a recoil or dispersion comparison on the same
excitation remains open. For OW-27 the local price response can
change a clock without supplying a gravitational redshift.
