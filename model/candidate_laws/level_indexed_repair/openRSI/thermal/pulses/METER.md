# What can one receiver measure without a survey?

**2a and 2b · OW-26 and OW-27 · opening 1486.** Let 3 and 10 buy work in any order, and compare two clearances with the same working balances. Observer 38 needs just two counts from its own book. Write $p$ for receipts from 21 and $q$ for receipts from 23. Then

$$
\widehat W=\frac{20}{9}(4p+q)
$$

measures the total purchases to within **164/9 work units**, however long the exposure. At 21 count 38 and 8 instead. Neither observer needs the initial or final door positions, dispatch dates, number of purchases, another journal or intervening clearance marks. Both need the exposure boundaries and the allowed donors. Every receipt increases this reading. Its increments measure work. A separate test below asks whether they can also serve as elapsed time.

**With a calibrated launch, [the optimal estimate](ADMISSIONS.md) has error at most seven units from launch.** For unknown earlier history the interval counts alone give error fifteen. Saving one of three possible reports at the first cut reduces this to fourteen. These estimates address total purchases. The timing comparison below retains the original positive linear increments.

## Finite proof

For the individual amounts $X$ bought at 3 and $Y$ at 10, observer 38 uses the first two rows of this table. Observer 21 swaps the two donor names. All entries use ninths of a unit.

| Estimate times nine | Values at workers 19, 8, 21, 38, 23, 10, 3, 40 | Maximum error bound times nine |
|---|---|---:|
| $144p-42q$ | 9, 27, 63, 18, −9, 0, 9, −3 | 246 |
| $-64p+62q$ | −3, −9, −24, 1, 27, 9, 0, 9 | 167 |
| $80p+20q$ | 6, 18, 39, 19, 18, 9, 9, 6 | 164 |

Give collection value zero. For each issue $u\to v$ add the reading increment from that row plus $V(v)-V(u)$. The increment is zero unless the receiver is 38. Summing over deliveries cancels internal balances, leaving nine times the estimate error. The donor values subtract exactly the quantity being measured. These values certify an identity on the [three doors per worker](../standalone.py).

At each worker the three possible addends sum to zero. Each complete turn therefore cancels. A remaining one or two issues cost at most the largest absolute single addend, since any two sum to minus the third. The [reader](meter.py) checks the table and sums these eight maxima. Reflecting the contacts exchanges 21 with 38 and 3 with 10. The proof uses only the three-door counts, so the reflected order of doors is immaterial.

When every worker finishes a whole number of turns the three estimates are exact. In the first [pulse program](README.md) 38 counts 69 from 21 and 192 from 23, giving 208 at 3 and 832 at 10. Both observers recover both amounts separately on all 24 programs, including the grouped purchases that spoil the spectral prediction.

**Why the error matters.** In the [earlier archive](../cycles.json.gz) purchase 1,041 at 10 changes neither 21's nor 38's book, even keeping all their issues. Exact inference for arbitrary stops from these books alone is impossible. For every pair of clearance boundaries in the 2,080 single and 40 joint admissions, the worst absolute errors across commands, priorities and the two receivers are 219, 142 and 145 ninths respectively in the local donor convention. The replay takes the range of cumulative errors. This covers 17,320,480 overlapping receiver intervals, including repeated readings.

## Can these two work meters also tell time?

Give each receipt from the opposite meter weight four and each other receipt weight one. In these units both meters finish at 468 in every mixed program. Add a constant offset $d$ to 21. Comparing just the direct payments, the receipt funding a dispatch must precede its delivery. **An offset of one passes on all 24 programs.**

Now include all paths in the eight signed books, matching each dispatch by contact and ordinal. Write $x_i,y_j$ for the weighted totals at receipts $i,j$ of 21 and 38. Each path from 38 to 21 requires $d>y_j-x_i$, and each reverse path requires $d<y_j-x_i$. The [causal comparison](../rate_transfer.py) checks the latest predecessor on the other book for each receipt. No service date is assumed.

| Programs | Number | Strict lower bound | Strict upper bound |
|---|---:|---:|---:|
| Alternating equal purchases | 4 | 0 | 1 |
| All grouped or unequal purchases | 20 | 2 | 1 |

Thus the direct contacts missed a contradiction. In the second group even a different offset per program cannot work.

**Minimum correction.** Allow each reading to move by at most $e$ in either direction after the offset. The lower and upper bounds relax by $2e$ each, so the second group requires $e>1/4$. Every such tolerance suffices on this finite order. Choose $d=3/2$. No earlier weighted date exceeds a later comparable one by more than $1/2$. At each dated receipt take the maximum of its own and all preceding dated readings, then subtract $1/4$. This changes each reading by at most $1/4$ and preserves weak order. Add a strictly increasing perturbation in a topological order smaller than the remaining tolerance. Undated events can be inserted between the ordered dates. This is an existence proof using the shared histories. It supplies no physical timing instrument.

This retrospective check measures admitted work independently of elapsed time. To use it for gravity still requires a link to source energy and independent clock and trajectory measurements. Run `python3 -IBS meter.py` here after the [pulse replay](README.md#reproduce).
