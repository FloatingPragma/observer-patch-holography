# How much can two clocks agree on?

**2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** Observers 19 and 40 each count local receipts. They ask whether each tick could have a fixed duration in a stationary comparison of the two books. A common change of units is free. Each clock can have its own origin. We use the signed order alone, with no dates assigned by the laboratory.

**Same amount, different answer.** On the same opening and funding, 19 records 31 receipts and 40 records 32. Equal periods fit when the two donors pay together. When one clears before the other starts, **no constant periods fit**. In a separate long experiment a ratio of mean periods is fixed exactly in the repeat limit. There is a simple reconstruction with that ratio and a bounded phase error on every tick. A stationary interpretation as proper time still needs independent evidence.

[New records](split_rates.json.gz) · [Acquisition](acquire_split_rates.py) · [Exact replay](rate_transfer.py) · [Separate sponsor experiment](../../experiments/tidal_shape/registration/sky/clocks/README.md)

## A clock comparison with no timed flights supplied

Write $A_i$ for receipt i at 19 and $B_j$ for receipt j at 40, starting at one within each trial. Use each worker's local order and match the kth issue to the kth receipt on each working contact. Take transitive closure. No grant order, clearance order between sites, physical signal speed or waiting time is added.

For every $B_j$ retain the last $A_i$ in its past, if any, giving a pair $(i,j)$ in P. Reverse the question to get Q, still listing i first. Try dates $i$ at A and $rj+b$ at B. Here r is the **duration per tick at 40 divided by duration per tick at 19** in the proposed comparison. The exact test is
$$
 r>0,\qquad \max_{(i,j)\in P}(i-rj)<b<\min_{(i,j)\in Q}(i-rj).
$$
Empty sides impose no restriction. Compare each lower bound with every upper bound to eliminate b. This is sufficient too. Every comparable pair of assigned dates respects order. The remaining finite events can be inserted between them respecting precedence, with ties allowed only between incomparable events. For example, insert unassigned minimal events after their assigned predecessors and before the earliest assigned successor. The fitted dates have no authority over events the observers have not compared.

## The source test

Use the [two side amounts](PROFILE.md) L at 21 and 3, R at 38 and 10. On a complete return of the doors, the balance equations give
$$
 c_{19}=3(9L+4R)/130,\qquad c_{40}=3(4L+9R)/130.
$$
This suggests $r=(9L+4R)/(4L+9R)$, the ratio of receipt counts for a repeated source. Try one for a blank exposure. On the 384 earlier exposures this value passes the order test in every case, including incomplete turns. That check was retrospective. Across exposures a single constant would have to be both above $17/9$ and below $8/15$. Observed counts alone do not set a proper duration.

For the follow-up repeat the common 72 initial probes at 10, then give 104 units each at 3 and 10. Compare joint admission with both orders of separated admission. Clear fully before the second part in the separated cases. Hold contacts, amounts, priority and preparation fixed within a comparison. The prediction before acquisition was acceptance of equal periods on the joint arm and failure of every fixed pair on the other two.

| Command | Joint | 3 then 10 | 10 then 3 |
|---|---|---|---|
| 0 | $26/29<r<25/22$ | $r>16/9$ and $r<8/15$ | $r>17/9$ and $r<4/7$ |
| 1 | $29/31<r<25/22$ | $r>14/9$ and $r<8/15$ | $r>19/10$ and $r<4/7$ |

Both priorities give the table. Reversing the worker traversal preserved every byte. All eight receipt totals and final doors agree across the three arms within each preparation. The contradiction in each separated arm survives hiding even the intermediate clearance. A different fitted period for each preparation cannot rescue constant periods within a separated exposure.

## A single repeatedly funded donor

In the [earlier cycles](PAYMENTS.md) pay one at 10 and clear, 2,080 times. Two successive laps of 1,040 admissions give identical signed books, including 96 ticks at 19 and 216 at 40 per lap. Work balance suggests $r=4/9$. Even allowing the ratio to change, the exact order test requires

| Command | Strict lower bound | Strict upper bound |
|---|---:|---:|
| 0 | 33/74 | 63/142 |
| 1 | 4/9 | 4/9 |

Neither interval contains a number. But the mean ratio has a finite justification. Every receipt in the second lap has a predecessor on the other book in the two laps. The closed door cycle repeats its signed payments under continued single admissions. At each clearance there is no outstanding ticket. Thus, after the first lap, the latest predecessor on the other book is always in the current or immediately preceding lap. The index pairs translate by $(96,216)$ per repeat. A possible earlier predecessor outside those two laps cannot improve the bound.

Suppose each observer's reconstructed dates stay within a bounded error of its own straight line of positive slope on arbitrarily many repeats. Relative to A's unit the difference $i-rj$ changes by $96-216r$ at each translation. A nonzero drift eventually violates a comparison in P or Q. Hence **$r=4/9$ is necessary** in this repeat limit. The finite replay checks two laps. The extrapolation concerns the mathematical repetition of this protocol.

## A rule using just the latest earlier tick

Take nominal dates $9i$ and $4j+b$. Let each date differ by at most $\epsilon$ times **one** nominal period of that clock. This bounds accumulated phase, whereas the [eight-clock test](PERIOD_CLOCK.md) bounds individual interval lengths. Set $L_*=\max_P(9i-4j)$ and $U_*=\min_Q(9i-4j)$. Both are unchanged by extending the two observed laps. Necessary conditions are
$$
 L_*-13\epsilon<b<U_*+13\epsilon.
$$

| Command | $L_*$ | $U_*$ | Choose b | Infimum of $\epsilon$ |
|---|---:|---:|---:|---:|
| 0 | 0 | −1 | −1/2 | 1/26 |
| 1 | 2 | 2 | 2 | 0 |

Both infima are strict. To see sharpness take any slightly larger $\epsilon<1/2$. Give each receipt a window of the stated half-width. Assign it the later of its own lower endpoint and the lower endpoint of the latest opposite receipt in its past plus a small positive margin. Omit the second term when there is no such receipt. Use the midpoint b in the table and a margin smaller than both the strict slack and one comparison unit.

The assigned date fits the window by the two inequalities. Consecutive windows on one clock are disjoint. If $A_i$ precedes $B_j$, the lower endpoint at $A_i$ is strictly below the assigned date at $B_j$. Any second term raising $A_i$ comes from a strictly earlier B tick, whose lower endpoint plus the margin still precedes $B_j$. The same argument works in reverse. This proves feasibility on every finite repeat. The replay checks **4%** with margin $1/100$ directly on every recorded cross comparison. These are reconstructed dates from shared causal information. The experiment did not measure such a margin or phase shift.

A correction depending only on the three local phases cannot do this at the forced mean ratio. In command 0, $A_{131}$ precedes $B_{295}$ while $B_{214}$ precedes $A_{95}$. Both pairs give $9i-4j=-1$ and have identical indices modulo three on each side. In command 1 use $(122,274)$ and $(2,4)$, with value 2 and the same reversal.

**Scope.** This establishes a compatible timing comparison on two books under a particular preparation, with no absolute scale. It does not predict gravitational redshift. A stationary clock model would still need a check that changing the source does not merely change the flow of work into the clock, plus independently controlled paths and delays. No universal tick or global clock is assumed.

Run **python3 -IBS rate_transfer.py** beside [standalone.py](standalone.py), [profiles.json.gz](profiles.json.gz), [cycles.json.gz](cycles.json.gz) and [split_rates.json.gz](split_rates.json.gz). Run **python3 -IB acquire_split_rates.py** in the reference environment to regenerate the new books.
