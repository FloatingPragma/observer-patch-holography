# Can two identical notebooks keep the same time?

**2a and 2b · OW-27 and OW-26 calibration · bounded Level 202 opening 1486.** Move one grant from observer 3 to 21. Observer 40 receives exactly the same marks and makes exactly the same payments. If 40 assigns the same relative durations both times, then **10 cannot treat all its entries as equal ticks**. This holds even if 10 changes its unit and starting point between experiments. No energy limit, steady signal delay or particular formula at 40 enters.

[Registered test](DRIFT_PLAN.md) · [Native records](drift.json.gz) · [Order check](drift.py) · [A compatible clock using 23](PULSES.md)

## What the observers can check

Use the command 1 clearance in the registration. A gives x to 3 and B gives x to 21. Both give y to 10. At 40 count receipts. At 10 count every entry, both issues and receipts. The eight notebooks order each local sequence and place each issue before the matching receipt by directed ordinal. No time is assigned to a scheduler step. Both worker traversals agree. For each grant size the signed book at 40, its opening receipt count and its complete incoming sequence of marks agree across both placements and both intake priorities.

Take x = 40 and y = 120, ordinary priority. The arrows are strict paths in that order.

| At 40 | A | B |
|---|---|---|
| Early | 40[1] → 10[9] → 10[92] → 40[10] | 10[3] → 40[1] → 40[10] → 10[73] |
| Late | 10[145] → 40[16] → 40[28] → 10[254] | 40[16] → 10[120] → 10[219] → 40[28] |

Translate dates into 40's units separately in each trial. Allow any strictly increasing dates at 40 that transfer up to positive scale and origin. They may depend on the **whole** local record above. The early interval at 40 contains 83 gaps in A but fits inside 70 gaps in B. Late, it fits inside 109 in A and contains 99 in B. A steady price per gap at 10 would require the B to A price ratio both above 83/70 and below 109/99.

## The exact amount of variation

Let $L$ be the early count ratio and $U$ the late one, both A over B. The ratio of **mean gap durations** B over A exceeds $L$ early and is below $U$ late. Let $C_A,C_B$ be the longest divided by shortest positive entry gap within each run at 10. Thus $C_A C_B>L/U$ and the larger spread must exceed $\sqrt{L/U}$.

| x, y | Intervals at 40 | Ordinary L, U | Reversed L, U | Infimum of larger spread, both priorities |
|---|---|---|---|---|
| 40, 120 | 1–10 and 16–28 | 83/70, 109/99 | 6/5, 109/99 | √(594/545) ≈ 1.0440 |
| 80, 240 | 1–22 and 28–49 | 199/156, 93/88 | 50/39, 93/88 | √(4400/3627) ≈ 1.1014 |
| 160, 480 | 4–37 and 52–112 | 315/239, 521/511 | 158/119, 520/511 | √(5767/4420) ≈ 1.1423 |

**Why sharp?** In A date entry $j$ at $j$. In B use $\min(h+Lj,g+Uj)$, aligning the two early bracketing pairs at equality on the first line and the two late ones on the second. In the worked case $h=9-3L$ and $g=145-120U$. For every receipt at 40 the replay intersects its time windows from the latest preceding and earliest following entries at 10 in every run. The endpoints are nondecreasing and the closed intersections are nonempty. Thus shared nondecreasing dates exist. The reversed construction works for both priorities at once.

Above the time where the lines cross, stretch **all** dates continuously by a factor $C=\sqrt{L/U}$ about that point. A's slopes become 1 and C, B's become L and CU, with $L/(CU)=C$. A gap straddling the change has an intermediate price. To restore strict comparisons identify only the matching 40 receipts across runs. No directed cycle can result, since paths between receipts strictly increase their ordinals. Perturb dated events by an arbitrarily small positive multiple of their topological ranks in this finite order. All strict inequalities survive and all required ties break. The remaining events fit between the dated ones by order. This establishes an infimum per size, allowing independent choices at 10 across runs.

**Control.** At 40 and 40, $j$ in A and $1+4j/3$ in B give open intersections at all twelve receipts, so strictly increasing dates fit without changing any entry price within a run. Additional controls on using a [common mark price](FORTY.md), [recognizing a placement](STARTUP.md) and [routing a return](BYPASS.md) test different assumptions.

**Physical scope.** These are restrictions on transferring a timing rule. An observer with a separate clock reading could distinguish the two runs even when the signed records agree. Changing the time assigned to entries in 40's units can reflect handling, the chosen subdivision or a changing conversion. The data alone give no gravitational redshift. A physical test would have 10 independently measure elapsed ticks over the four bracketed spans and compare their rates with 40's own early and late readings, on the same paired records.

Run `python3 -IBS drift.py` for the saved data or `python3 -B acquire_fronts.py --drift` in the project environment to repeat the native comparison. [Registration commit](https://github.com/FloatingPragma/observer-patch-holography/commit/d1cfc2ad7ea8c31165c8f338a3326958acf7671c).
