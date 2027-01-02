# How many units must 3 hold back?

**2a and 2b · OW-26 and OW-27 calibration · opening 1486.** The
[nine-unit forecast](RESERVE_PLAN.md) missed at 40 on the second pair.
One more unit changes which payment carries a mark through 38. The
[revised test](PHASE_PLAN.md) follows from the same integer service rule.

Compare purchases of $104m$ and $1040-104m$ at 3. Observer 10 gets the
complement to 1,040 in each trial. Hold back $d$ units at 3 in both
and restore them after its payment number $70m+10$ to 8. What is the
least nonnegative integer $d$ for which **both** endpoints can tell the
trials apart from their incoming marks through receipt $31m$?

| Purchases at 3 | Through receipt | Least d | First differences at 19, 40 | With one less unit held |
|---|---:|---:|---|---|
| 104, 936 | 31 | 10 | 31, 31 | 31, 33 |
| 208, 832 | 62 | 14 | 61, 61 | 61, 63 |
| 312, 728 | 93 | 9 | 93, 93 | 94, 93 |
| 416, 624 | 124 | 10 | 124, 123 | 124, 126 |

Compare the whole prefix. At 208 the marks at 40 already agree again
on receipt 62.

## Why a short calculation suffices

Count marks from the clearance, clipping older ones to zero. Use command
zero and either priority. Compare the [service replay](warning.py) after
36 steps with 40 units each and after 62 steps with 60 each. Both donors
pay three on every visit. Their peak net spending is respectively (30,28)
and (50,48) in the order 3,10. The active side, doors and remaining funds
coincide. Both endpoints have six more receipts, every worker knows both
marks six higher and 3 has paid 8 thirteen more times.

Thus for grants at least 30 and 28, raising both by 20 inserts this
block. Surplus beyond the peaks just stays at each donor through the
cut. Subsequent payments agree because balances and doors agree.
Updating marks by maxima and counting receipts preserves the shift.
Old marks before the first cut agree because the donors pay in full.

Remove $5m-2$ blocks. The deadline becomes $12+m$ and the restoration
payment becomes $36+5m$. The smaller grant becomes $40+4m$, less $d$
when it is at 3. The larger grant is at least 120 even after withholding.
Cap it at 120. The [check](reduction.py) tries every hold from zero up
to the first success. Through two receipts past the reduced deadline,
the capped donor always pays in full and restoration has yet to occur.
So neither the cap nor replenishment changes the comparison.

## Where 40 loses the mark

For 416 the reduced grant at 3 falls from 47 to 46. Follow 19's receipt
14 through 8, 21, 38 and 23 to 40. In both cases the seventh payment
from 21 to 38 carries it. With 47, that payment reaches 38 before its
seventh payment to 23. With 46 it misses that payment and goes with the
eighth. The mark first reaches 40 on receipt 15 or 17 respectively.
Adding back 108 receipts gives 123 or 125. The comparison trial at 624
also receives it on 123. This explains why nine held units leave the
marks equal at 40 through 124.

Run `python3 -IBS reduction.py`. These minima concern the specified
delayed grants and receipt deadlines. The proof uses no service step
as an elapsed time and assigns no physical delay to a payment.
