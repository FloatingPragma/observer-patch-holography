# Two signed exit readings add in quadrature

**2a and 2b · OW-19 · Bounded Level 202 opening 1486.** On either complete single-donor cycle, observers 19 and 40 record a signed sum with variance **1/5** for one grant at 10, **1/5** for one at 3 and **2/5** for both together. Reversing either observer's sign preserves all three variances. The [unsigned receipt count at 19](GRANTS.md) fails this addition test on the very same releases.

## The two local measurements

Start at clearance. Only 19 and 40 have one working contact and two numbered doors to collection. Each reports new issues through door 0 minus new issues through door 1 up to the next clearance. A return to the working neighbour through door 2 contributes zero. The laboratory marks the interval, including blank books. Each observer records its issues between ticks of its own receipt clock. Collection sends no receipt back.

For a local count linear in the three issue totals, reversing sign when the collector labels are exchanged forces weights proportional to $(1,-1,0)$. We count each exit in one payment unit. This choice tests the difference between two collector channels. Its application to gravity is open. The reader was chosen retrospectively.

Use the [original cycles](cycles.json.gz) and [single and paired follow-ups](joint.json.gz). The [door comparison](../phase_marks/DOORS.md) identifies 2,080 possible cleared reports $h$. A grant translates the report by $T_{10}$ or $T_3$. Both translations have two cycles of length 1,040. The archive traverses both cycles of 10, testing all three releases on matching starting reports. Grouping the same readings by cycles of 3 uses the proved translation. Each table counts one complete cycle with equal weight per admission. It holds on **each** of the four cycles, under either intake priority.

| Release | +1 at 19 | +1 at 40 | Both nonzero, per sign combination |
|---|---:|---:|---:|
| 10 | 32 | 72 | 0 |
| 3 | 72 | 32 | 0 |
| 10 and 3 | 104 | 104 | 8 |

Each −1 count equals its +1 count. Thus the two-channel covariances for the three releases are diagonal with diagonals $(4,9)/65$, $(9,4)/65$ and $(13,13)/65$. In particular a common single-grant variance for a linear combination requires equal absolute channel weights. Either signed sum then gives the stated result in payment units.

## Which cross term vanishes?

Let $A(h),B(h),P(h)$ be the vectors recorded on funding 10, 3 and both. By [order independence](../../RULE.md#1--substrate-and-local-transition), settling one grant first preserves the combined directed counts. The records satisfy
$$
P(h)=A(h)+B(T_{10}h)=B(h)+A(T_3h).
$$
These are two ways to account for the payments. The simultaneous tickets do not identify a donor.

**A pointwise constraint.** Every grant site has at least one collector contact. The first worker to issue four times would have received at most once from each working neighbour, since every neighbour has issued at most three times. Its grant plus its working degree is at most three, and it must retain its initial unit. Hence no fourth issue is possible. Each unfunded leaf therefore receives at most once. In either serial accounting the two contributions have disjoint support at the leaves. Their squared vector lengths add on **each** starting report, for any prior. This alone does not give variance addition for their scalar sum.

**A measured cancellation.** On each long cycle the joint table of the two vector contributions is invariant under reversing either vector on its own. The [replay](imbalance.py) checks the full table in both orders. Thus the conditional mean of either contribution given the other vanishes, and every cross covariance is zero. For either relative orientation, the corresponding scalar table is

| First \ second | −1 | 0 | +1 |
|---|---:|---:|---:|
| −1 | 8 | 88 | 8 |
| 0 | 88 | 656 | 88 |
| +1 | 8 | 88 | 8 |

The readings are dependent. Both are nonzero with probability $2/65$, against $1/25$ under independence. Starting the two grants separately at the **same** h gives covariance $61/520$ instead of zero.

## What if the starting report is unknown?

Traversing a complete single-donor cycle removes dependence on the starting position and choice of cycle. Any mixture of those whole cycles works. Weighting particular positions arbitrarily has no such guarantee.

Repeated **joint** grants visit 20 positions. The archive follows two such cycles directly. Both give variance $2/5$ for either orientation. Grouping all the measured forks by joint translation gives 104 cycles. Each leaf separately has mean zero and variance $1/5$ on every cycle.

| Variance of 19 plus 40 | 1/5 | 3/10 | 2/5 | 3/5 | 4/5 |
|---|---:|---:|---:|---:|---:|
| Variance of 19 minus 40 on those cycles | 3/5 | 1/2 | 2/5 | 1/5 | 0 |
| Number of cycles | 8 | 16 | 68 | 8 | 4 |

For the fixed difference $P_-=P_{19}-P_{40}$, both single-grant contributions in either serial order still have mean zero and variance $1/5$ on **every** joint cycle. The translations commute and permute whole cycles. Thus for any unknown mixture of complete joint cycles the donor covariance in this orientation is measurable from the paired readings alone as $(\operatorname{Var}P_- - 2/5)/2$. Its possible range is $[-1/5,1/10]$.

## Limits on the source interpretation

Each sign is exactly the change in the indicator that the next issue uses door 1. The sum over a sequence telescopes. After 1,040 grants to one donor the net signal is zero. The finite two-donor result cannot by itself supply a positive variance linear in arbitrary dose. The [collar theorem](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/CollarPremiseDerivation.lean) also needs a physical source with common variance per unit ordinary mass and a calibrated radial count. Neither signed exits at the aperture nor the number of paid contacts establishes those premises or a prediction for motion and light.

Run **python3 -IBS imbalance.py** here. The reader checks both priorities against the archived journals and the change of next door. [Acquisition instructions](GRANTS.md#reproduce)
