# Where can S put a distant event on its own clock?

S and T can give a remote event a time coordinate and a radar range in **S's own receipt units**. On an ordinary bounded Level 202 run, T's 46th receipt already certified S's sixth receipt. S first learned that T had reached or passed receipt 46 on S's receipt 248. The two books bracket the event between 6 and 248 on S's clock. Their midpoint is **127**, and their half-width is **121**. This is a range defined by exchanging reports, including their waiting time. A physical signal speed and an independent turnaround and propagation calibration would give it a length interpretation. [Native endpoint books](books.json.gz) · [Independent reading](coordinates.py)

For each T receipt number $j$, take $u_j$ as the highest positive S credit already certified at T, and $v_j$ as the first S receipt to certify T credit $j$ or higher. Enroll every event with both reports. Causality gives $u_j\le t_j\le v_j$ for any dating in which S numbers its successive receipt events by their own credits. The midpoint and half-width define an observer convention. The interval itself follows from the exchange. The [original 247-credit round trip](README.md) starts at S credit 1. Sharing T's own book reveals that the same remote event already certified S credit 6, tightening the interval to 242 credits. One report can acknowledge several earlier events at once.

| Complete record panel | Contact depth | T events with both positive reports | Smallest to largest radar half-width in the respective S's credits |
|---|---:|---:|---:|
| Near source and target | 5 | 1,731 | 0.5–8.5 |
| Far source and target | 95 | 70 | 20–125.5 |

The two sources have different clocks. Each row keeps its own unit. If an observer models the endpoints as stationary, assigns one affine duration per S credit and knows that a signal covering the separation $R$ takes at least $R/c$ in each direction, then $R/c$ is at most the smallest half-width in its row. Reporting and handling can account for part of the observed interval. A change of the half-width alone establishes no displacement of the target. Erasing the source bit preserves every clock bracket on both preparations.

### A relative rate change that any dating must reproduce

| T receipt | Lower and upper S-coordinate dates certified by these two reports |
|---:|---:|
| 46 | 6–248 |
| 106 | 564–643 |
| 115 | 751–791 |

Between T receipts 46 and 106 the mean increase in S-coordinate date per T receipt is at most $(643-6)/60=637/60$. Between 106 and 115 it is at least $(751-643)/9=12$. **The later interval advances at least $720/637$ times as far per T receipt, a rise of 13.03% to two decimal places.** Both inequalities allow arbitrary waiting and asymmetric routes. They use only the causal bounds and the local counters. Identifying this change with gravitational time dilation or the rate of modular flow would require an independent physical calibration. On the short path, T receipts 1734, 1735 and 1737 give a separate pair of bounds, at least 2 then at most 1/2.

All 69 far events from T receipt 46 through 114 admit the same strictly interior affine dating, $t_j=10j-423.5$. Receipt 115 rules out **every** constant relative rate for all 70 brackets. For an affine hypothesis $t_j=a+bj$, each pair $i<j$ requires $(u_j-v_i)/(j-i)\le b\le(v_j-u_i)/(j-i)$. Intersecting the 69-event bounds yields $159/17\le b\le637/60$. The last event raises the lower bound to 12. This is a retrospective test of the committed books. Independently designated pilot marks can still provide a steady cadence on a calibrated preparation. [Clock comparison on a recoil target](../../../joint/prong_bearings/clock_range/README.md)

Run `python3 -IBS coordinates.py` here to reconstruct the intervals from both endpoint journals and the source-erased control.
