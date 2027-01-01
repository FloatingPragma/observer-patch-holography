# Can a work purchase time a reply?

**2a and 2b · Level-indexed repair v0.1 · bounded Level 202 · seed 1486.** Observer 8 can afford two issues after its third intake. Its own modular pointer can record either zero or one tick between the payment from 19 and the reply. The price stays the same. Assigning a duration to the wait requires an additional comparison.

[Stopped records](jobs.json.gz) · [Native purchases](jobs.py) · [Independent check](watches.py) · [First gateway](README.md)

## The experiment

Use the [eight observers](../../../../../../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/README.md) with 40 starting. Fill neither source, 21, 38 or both. Use both priorities and rotate the starting doors of 19 and 40 separately. The sponsors each send one working payment and two collector payments in each triple. The collectors give no reply.

Repeat with the sponsors registered together and with the relay and its payer registered directly. On independent copies buy three issues at the relay, granting one unit only on refusal. Stop just before its third intake, immediately after it and after it issues in response. Resume the unprobed history to match the return by sender, door and ordinal. Both service traversals produced the same records on all 288 cases. The [watch](../../../../../../../../RULE.md#2a--local-measurements) records phase and winding on each incoming credit. Outgoing issues append to the local journal without advancing that watch.

| Payment | Priority | Receipt and reply entries at relay | Credits at those entries | Grants before, after intake, after reply |
|---|---|---|---|---|
| 19 to 8 | Ordinary | 6 and 7 | 4 and 4 | 3, 1, 3 |
| 19 to 8 | Reversed | 5 and 7 | 3 and 4 | 3, 1, 3 |
| 40 to 23 | Either | 5 and 6 | 3 and 3 | 3, 2, 3 |

Reversing priority moves a side receipt inside the first wait. The first and last purchases are controls for the work made available at the intervening stop. Each job at 8 also buys the issue after the reply if the intake supplied it. The third purchase follows the entire outgoing group.

## A problem with spacing all three issues evenly

With the sponsors registered together, the complete expanded journal at each relay through the stop and all three work purchases agree across each nine-way rotation. Registering the pair directly gives the relay a new field, the [first gateway](README.md), which distinguishes its payer's three starting doors. These are different instruments.

Here is a test of a proposed conversion when the extra field is absent. Take the interval between the second and third working arrivals at the relay as its unit. Suppose each sponsor spaces **all** issues evenly, and transfer times in a trial are constant and common in units of the working period. Then the relay's unit is one working period. Assume the normalized duration of its wait is a function of the relay's own journal and purchases. This last assumption makes the same reading answer the same way across rotations. It is stronger than agreement on the historical records.

With starting door $h$ the sponsor's third working issue is entry $9-h$. Its reply arrives at entry 10, before the next triple. Hence the normalized round trip lies strictly between $h/3$ and $(h+1)/3$. Fix 40's starting door at zero. At 23 the nonnegative wait implies that the two transfers together take less than one third. This bound holds even if the common delay changes between trials.

* Start 19 at zero. The entire round trip takes less than one third, hence so does the wait at 8.
* Start 19 at two. The round trip exceeds two thirds. The wait at 8 must exceed one third.

The same relay reading cannot yield both answers. This rules out the **joint** assumptions on this menu. Allowing different link delays, adding the direct frame to the reading or changing how collector issues are dated can change the conclusion. A measured work saving alone cannot choose among these accounts.

## A test on the modular pointer itself

On the 360 rotation histories including later interventions, take four consecutive receipts from 19 at 8. Start at the first such payment under ordinary priority and the second under reversed priority. Their local credit offsets are always $0,1,3,4$. This is the pattern in the [earlier modular interval test](../../../../../../../../experiments/source_cone_geometry/free_release/source_motion/approach/guide_control/after_source/radial_control/two_job_clocks/MODULAR.md), now measured on these same traces.

If equal credit increments parametrize equal modular steps on **one fixed interval**, the reconstructed dates have the form of a fractional linear function of $z^j$, for credit $j$ and $z>0$, including the affine limit. Their cross ratio $(t_2-t_0)(t_3-t_1)/[(t_1-t_0)(t_3-t_2)]$ is $(z+1+1/z)^2\ge9$ by [the difference identity and held marks bound](../../../../../../../../experiments/source_cone_geometry/free_release/source_motion/approach/guide_control/after_source/radial_control/two_job_clocks/ClockMarks.lean). Four equally spaced arrivals give 4. Even allowing each arrival period to differ by a fraction $\epsilon<1/3$ from a common period gives an upper bound $4/(1-\epsilon)^2<9$. Thus a single such interval cannot supply this conversion while preserving regular arrivals. A clock based on other records or a varying received period remains possible.

Run `python3 -IBS watches.py` here. With the model dependencies run `python -IB jobs.py` to compare both traversals to the archive.
