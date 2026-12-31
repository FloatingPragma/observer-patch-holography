# Can two clocks share the timing of one moving surplus?

**Yes, for changes in duration under repeatable delays.** On a single purchase observer 135 hears 170, pays 174 and hears 100. In between, the payment route passes through two separately calibrated returns, one at 215 and one at 52. An extra step on either instrument adds the same duration g. Moving a step from one to the other leaves the total unchanged.

This is level-indexed repair v0.1, bounded Level 202, q97, seed 1477. We use the [settled account](source_race.py), supply the apparatus and compare the paid setup as well as the release. A step means changing a setting on a separate copy. All arrival orders below are exact for the listed openings in both native service orders. The settings share a preparation and give no population error estimate. The final law, proper time, inertia and electron mass remain open.

## 1 · What survives release?

We fund the empty contact at 266 once before turning the instruments. The earlier turns each cost a grant and park the payment. Release one additional unit at 170 and make no further interventions on the flight.

| Observer | First payer | Second payer | What the two marks enclose |
|---|---:|---:|---|
| 135 | 170 | 100 | Both returns |
| 215 | 264 | 260 | U, on settings m from 17 through 20 |
| 52 | 33 | 79 | T, on settings n from 10 through 13 |

The order is 135, 215 twice, 52 twice, 135. Each mark gives the same [work comparison](PEER_WEIGHT.md). On a copy the resident can pay all three neighbours for two more grants. With one unit withdrawn the bill rises to three and no later payments occur on the flight. Replacing it restores the bill and the entire remaining journal. The 16 settings on each of two mountings give 192 such comparisons. The work reading survives transport. The comparison cannot distinguish the original unit from its replacement.

## 2a · What the listeners can tell

The complete local release words of 135, 215 and 52 are each the same at every setting on a mounting. To read the change, ask for up to four reports from the flight. These comparisons use payments through the second mark at 135, with no settings, mounting instructions, prices or timestamps.

1. At 184 inspect the first issue after hearing 147. If it goes to 231, record zero. If it goes to 145, record one plus the number of issues at 145 between hearing 184 and paying it back.
2. At 205 count the issues between hearing 164 and paying it back. If one goes to 160, add the number of issues at 160 between hearing 205 and paying it back.

The sum d ranges from zero to six with multiplicities 1, 2, 3, 4, 3, 2, 1 per mounting. The [reader](peer_series_read.py) checks that \(d=(n-10)+(m-17)\) on all 32 releases. This is a reconstruction from compared records. No extra message carries the number to 135 during the run.

**Why four homes?** Require every pair of different answers to have different nonempty release words at a common reporting home. In the following comparisons exactly one home has such words, even using the whole release. This gives a lower bound of four for that reporting convention. No conclusion relies on a silent detector.

| Settings (n, m) | Only such home |
|---|---:|
| (10, 17) and (11, 17) | 184 |
| (11, 17) and (12, 17) | 145 |
| (10, 17) and (10, 18) | 205 |
| (10, 19) and (10, 20) | 160 |

## 2b · Why one step has the same value at both clocks

Use a common additive scale with positive delays between a receipt and each receipt reached by its responding issues. This includes handling. Assume equal delays on matching [local descriptions](PEER_MEMORY_PLAN.md) at both ends. Retain the purchases, earlier payments, ordered local histories, intake groups and issue positions. The [crossed returns](PEER_CROSS.md) give \(T_n=T_1+(n-1)g\) with \(g>0\). The following comparisons transfer that same g.

### Two meetings on one release

A late reply in the [rotation experiment](PEER_PHASE.md) suggested a way to compare a second route through 215. Buy three grants at 221 and one at 44. Let 16 compare payments from 7 and 29. Later, 178 compares payments from 221 and 225 before first paying 225.

* **[Original feeder](PEER_DOUBLE_PLAN.md).** We expected 174 to hear both 135 and 143 before paying. Instead, it heard 143 and paid 135 first in all 16 runs. The joint intake occurred at 135. All 16 predictions at observer 16 held. The meetings at 178 occurred one setting earlier than predicted. The [original records](peer_double.json.gz) remain in the comparison.
* **[Shorter feeder](PEER_DOUBLE_MOVE_PLAN.md).** Removing the trip from 44 to 67 and back moved the joint intake to 174. All 16 new orders at 178 matched the predictions. On four [separate releases](peer_move.json.gz) we bought just one grant at 264. The labels inside U matched for each m.
* **[Extra visit](PEER_SERIES_PLAN.md).** Adding the visit from 50 to 77 and back moved the meeting to m = 20 in both predicted cases. The six [earlier settings](peer_fourth.json.gz) gave 225 alone before the first payment to 225.

In each comparison start on the receipt at 221 from 176 and finish when 225 hears 178. The first path goes through 52, 16 and back to 221. The second goes through 215. These are paths between identical endpoint events within a release. Simultaneous arrival at a joint intake is unnecessary.

| Compared meetings | n at 52 | m at 215 |
|---|---|---|
| Original feeder, j = 7 then 8 | 7 to 8 | 17 to 18 |
| Shorter feeder, j = 7 then 8 | 7 to 8 | 18 to 19 |
| Shorter feeder then extra visit, j = 5 | 5 to 6 | 19 to 20 |
| Shorter feeder then extra visit, j = 6 | 6 to 7 | 19 to 20 |

Write the equality at each meeting as \(L+T_n=R+U_m\). In each row the two L lists match term by term, as do the two R lists. Subtracting gives \(U_{m+1}-U_m=T_{n+1}-T_n=g\). The [independent test](../../../../test_payment_series.py) traces the paths backwards using the raw journals.

### One flight through both clocks

In the [first series](peer_series.json.gz) we missed one mounting payment from 133 to 172. Four passage descriptions inside U differed on every run. Their signed difference from the calibration was constant, so it cancels from every comparison of changes. In the [repeat](PEER_SERIES_FIX_PLAN.md) we restored that payment. The [new records](peer_refit.json.gz) agree with the first series through the second receipt at 135. The later suffix changed in all 16 pairs.

On the repeat both inner intervals match the calibration exactly. The terms C outside them stay the same throughout. In each mounting separately the interval B at 135 therefore satisfies

\[
 B_{n,m}-B_{10,17}=d g.
\]

For instance, (10, 20), (11, 19), (12, 18) and (13, 17) all give the same duration. On the repeat \(B_{n,m}=C+T_n+U_m\). Positivity immediately gives \(B_{n,m}>(9+d)g\). The [integer check](PEER_PHASE.md#how-long-can-the-return-to-135-take) shows that the lower limit is sharp and that every larger ratio fits. A repeated work price and a shared change of duration do not determine elapsed seconds or rest energy.

## Replay

Run the following from this directory. The first three commands use the archived journals. The acquisition commands require the native dependencies and compare both service orders to the archives.

~~~sh
python -IBS peer_phase_read.py
python -IBS peer_series_read.py
python -IBS peer_series_limits.py
python -IB peer_phase.py
python -IB peer_double.py
python -IB peer_double.py --move
python -IB peer_double.py --extra
python -IB peer_series.py
python -IB peer_series.py --fix
~~~
