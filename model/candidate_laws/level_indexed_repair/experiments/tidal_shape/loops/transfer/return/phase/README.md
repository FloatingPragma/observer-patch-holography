# Which observer’s interval encloses the other?

**2a and 2b · OPH-09 and OW-27.** Observer 5 keeps the same 223 signed entries when one unit changes hands. In one experiment two receipts at 31 bracket **the whole return** to 5. In the other they fit **inside one step** at 46. No choice of clock origin changes either ordering.

Use the [original return](../README.md) on [opening A](../../../SOURCE.md), q97, bounded Level 202, seed 1477, after 18[57]. Start with seven for each of twelve buyers and move one from 46 to 14. Move one more in either direction below. A bracket names a receipt on that observer’s own count. Every arrow follows signed entries or matched deliveries. Intermediate entries can intervene.

| Last transfer | Order forced by the books |
|---|---|
| 31 to 50 | 31[203] → 5[257] → 5[258] → 12[258] → 27[208] → 46[188] → 46[190] → 27[209] → 12[259] → 5[259] → 31[205] |
| 50 to 31 | 5[258] → 12[258] → 27[208] → 46[189] → 31[203] → 31[205] → 46[190] → 27[209] → 12[259] → 5[259] |

On separate registrations, 12 at 258 and 259 and 46 at 189 and 190 both learn 31’s counts **203 then 204** in the first case, **202 then 205** in the second. Reversing intake priority at 31 preserves both comparisons. The same nesting reversal is already present between 31[200,202] and 46[186,187].

## What a common duration assignment would have to do

Suppose comparable positive intervals respect strict causal nesting in each experiment. Call the span 31[203,205] $V$, the span 5[258,259] $N$ and the span at 46 from the receipt from 27 to receipt 190 $W$. Number the cases as above. Then

$$V_1 > N_1 > W_1,\qquad V_2 < W_2 < N_2.$$

If the two identical signed histories at 5 warrant equal $N$, the excess of $V_1$ over $V_2$ even exceeds 5’s span from 257 to 258 in the first experiment. Equating the two $V$ instead requires $W_1<W_2$ despite two receipts versus one. The ratio of mean durations per receipt at 31 versus 46 would have to change by a factor $2(V_1/W_1)/(V_2/W_2)>2$. A common rescaling cancels. The records do not supply a duration assignment or a gravitational interpretation. [Fixed travel and two different waits](flights/README.md) shows the residual ambiguity.

## Can 46 predict the next turn?

In [120 reserved trials](PLAN.md) with one more transfer on A and B, 62 met the early condition at 46. The proposed pattern at 46 recurred in 23. Only nine had the specified successive contacts at 12, with six correct pairs of marks. Just 35 requests reached 31 and 24 had a subsequent payment back. The forecast of zero or two more receipts there matched all 24, split eight and sixteen. Missing events count as failures. **Only six of 62 joint forecasts passed**, versus three for either constant choice.

The [grant measurement](funds/README.md) replaces this short extrapolation. The [later return experiment](funds/forecast/README.md) forecasts missing contacts too. Neither identifies a moving body from a payment.

Run `python3 -IBS read.py` for the [independent replay](read.py) of [the signed books and marks](phase.json.gz). With NumPy and a C compiler, `python3 -IB acquire.py` checks the [native registrations](acquire.py) under both service traversals. Matching copies are dependent.
