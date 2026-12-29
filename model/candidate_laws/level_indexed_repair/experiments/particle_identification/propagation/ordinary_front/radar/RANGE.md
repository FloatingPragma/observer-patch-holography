# How far away could a stationary correspondent be?

T's 46th receipt knew about S's sixth. S learned about that receipt on its 248th. S can assign the remote event a radar date of 127 and a radar half-width of 121 in its own receipt units. Some of those 242 credits may have passed while a relay waited. The rest of the books place a much tighter limit on a stationary separation. [Endpoint books](books.json.gz) · [Radar dates](COORDINATES.md)

Suppose S assigns a constant duration to each of its own receipt intervals, the two end stations are at rest in one flat laboratory description, and information crosses their separation no faster than light. Let one S interval be the unit. If an independent calibration bounds T's longest receipt period divided by its shortest by $K$, the stamps give the following **sharp upper limits on one-way light time**. Waiting can differ on every report in both directions. All values down to arbitrarily small positive separation also fit in each numbered example.

| Assumption on T at the far pair (95 contacts) | Maximum in its S periods | Assumption on T at the near pair (5 contacts) | Maximum in its S periods |
|---|---:|---|---:|
| Arbitrarily variable | 20 | Arbitrarily variable | 1/2 |
| Longest ≤ 2 × shortest | 701/38 ≈ 18.45 | Longest ≤ 10 × shortest | 1/4 |
| Longest ≤ 1.5 × shortest | 991/86 ≈ 11.52 | Longest ≤ 6 × shortest | 1/8 |
| Longest ≤ 1.25 × shortest | **43/14 ≈ 3.07** | Longest ≤ 5 × shortest | **1/14** |
| Constant | No stationary fit | Constant | No stationary fit |

The tolerance is a calibration one could bring to this experiment. The two S clocks belong to different runs. The table constrains the endpoint stamp sequences through clearance, including the one-way reports for which the other end sent no final confirmation. The source-bit-erased controls give the same bounds.

### How do the observers know the bound is sharp?

Write $u_j$ for the latest positive S credit known at T receipt $j$, and $v_j$ for the first S credit acknowledging $j$ or higher. Omit a boundary when its report is absent. For one-way light time $d$, the possible dates of T's events on S's clock obey $u_j+d≤t_j≤v_j-d$. Consecutive T dates must differ by between $h$ and $Kh$ for some $h>0$. These constraints allow any extra time spent in transit or waiting.

Every earlier/later pair of dated boundaries bounds a mean period. The [exact rational reader](stationary_range.py) uses pairs giving the largest lower and smallest upper period constraints to tighten $d$ until they are compatible. Any larger $d$ violates at least one pair or an individual window. It then constructs a time for **every** T receipt and checks each reported S→T and T→S stamp. For example the far bound at $K=5/4$ excludes a four-period light time even if every relay delay is left free.

Without a tolerance, the narrowest complete window bounds $d$ by half its width. For any smaller $d$ all finite windows have slack. Their left and right boundaries are each nondecreasing, so increasing event dates can be chosen inside them, including the initial or final one-sided windows. Equality at the listed limits allows instantaneous handling. Reading the limit as a supremum also covers strictly positive handling. Delayed or bundled reports can realize the endpoint comparisons at shorter separations. This reconstruction leaves intermediate relay clocks unspecified.

Run `python3 -ISB stationary_range.py` in this directory. A synthetic steady pair checks the positive case. The native comparisons use the original bilateral receipts. Measuring a minimum distance would require an independent upper limit on handling and excess path length, or a second ranging instrument. To express an upper bound in metres, multiply the table entry by the calibrated S period in seconds and the signal speed in metres per second. [Relative motion and the stationary control](MOTION.md)
