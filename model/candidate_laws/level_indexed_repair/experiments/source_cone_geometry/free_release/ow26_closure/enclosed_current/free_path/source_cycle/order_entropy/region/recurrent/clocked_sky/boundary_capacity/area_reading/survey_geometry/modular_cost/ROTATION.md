# One inward payment rules out a common section price

**2a and 2b · OPH-15 and OW-26.** Keep the [internal contact and conditioning rule](INSIDE.md). Require the same area calibration on the three pairs of 0 with 7, 33 and 65. A change of three consecutive grants preserves all the work volumes on 33's clocks. The three sections just permute, while the three entropy slopes sum to a nonzero number. This rules out **every common intrinsic section reading averaged across marks**, even one using all budgets.

[Three native circuits](rotation.json.gz) · [Replay](rotation.py) · [Work surveys](budgets.json.gz)

## Which reading changes?

Use the four homes at Level 2, seed 2026, reversed priority. After warm-up the balanced circuit spends 432 grants. Each recurrent opening and buyer occurs twice. At science purchases 5–7 and 11–13 the next doors start at 1220 in order 0, 7, 33, 65. The following comparison was predicted from the census before repeating it on the continuous banks.

| Funding order | Numbered terminal payments | Next doors after the middle issue | Contacts with 7, 33, 65 |
|---|---|---|---|
| 0, 33, 65 | 7/0, 33/0, 65/1 | 2111 | $+,\emptyset,-$ |
| 65, 33, 0 | 65/1, 33/0, 7/0 | 1012 | $-,+,\emptyset$ |

Replace the first occurrence with the second order, or separately the second with the first. A plus is payment by 0 and a minus is payment to 0. In the first setting 65 last paid 0, in the second 7 last paid 0. Thus the [conditioning bit](INSIDE.md#what-counts-as-an-inside-record) $C$ is zero in both cases even though 33 started the purchase. Observer 7's last door matches 33's numbered collector door in the first case only. The extra registration used in the earlier positive result detects this variation.

Both changes preserve buyer totals, total issues at each home, all subsequent doors and the positions of all of 33's marks. Only the middle marked setting changes on those clocks. The two other terminal payments exchange positions.

## A test independent of the budget weights

Let $t$ be the fraction of the balanced preparation replaced by the first changed circuit. At outlet 0 one mark out of 72 changes. For $S_j=H(Y_j\mid C)$, differentiating at zero gives $72 S'_j=\ln(n_\text{old}/n_\text{new})$ with the two outcome counts taken in the changed stratum. The mass in each stratum stays fixed.

| Pair | Counts for $+, -, \emptyset$ at $C=0$ | $72 S'_j$ |
|---|---|---:|
| 0 and 7 | 4, 24, 20 | $-\ln 6$ |
| 0 and 33 | 40, 0, 8 | $-\ln 5$ |
| 0 and 65 | 4, 24, 20 | $\ln(6/5)$ |

The reverse control negates every slope. The unused outcome of 0 and 33 remains absent.

For each [work survey](BUDGETS.md) the six scaled squared ranges in order 0–7, 0–33, 0–65, 7–33, 7–65, 33–65 change from $(x,y,z,t_1,u,v)$ to $(z,x,y,u,v,t_1)$. The replay checks budgets 1 through 18. Every further block adds the same cyclically invariant vector. This matches all tetrahedra by a single relabelling taking 7 to 33, 33 to 65 and 65 to 7. The midpoint volumes agree separately. Any common function of the intrinsic geometry with its cut distinguished must permute across the three pairs.

Consequently the sum of the three derivatives of mean section readings is zero. The sum of entropy slopes is $-2\ln(5)/72$. For **any** common gain at least one absolute residual is at least $2\ln(5)/216$ nats per unit of $t$. The reverse order reverses the summed discrepancy.

A rule that identifies the clock vertex, uses the direction of a recorded payment or changes the entropy being counted is a different proposal. The [positive fit through budget 38](THIRTY_EIGHT.md) holds the $C=0$ records fixed. Gravity still needs an independently justified choice of physical region, entropy and area.

Run `python3 -IBS rotation.py` here or `python3 -IB rotation.py --acquire` in the reference environment to repeat all three circuits.
