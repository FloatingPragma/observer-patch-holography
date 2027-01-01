# Can 77 expose a wait hidden between two receipts at 46?

**2a and 2b · OPH-09 and OW-27.** In the [equal-work pair](../README.md#can-matching-all-available-work-remove-the-difference), 46 sends payment 37 to 27 between receipts 188 and 189 in both openings. At 27 the same six signed entries carry it from arrival at 206 through dispatch after 208. But 46 gets the reply at 189 on A and 190 on B.

| Reader | Receipts | Opening A | Opening B |
|---|---|---|---|
| 46 | 186, 187 | 27 then 31 | 31 then 27 |
| 46 | 188 | 71 | 71 |
| 46 | 189, 190 | 27 then 31 | 31 then 27 |
| 77 | 113, 114 | 100 then 50 | 50 then 100 |

## A strict comparison with no contact prices

Let $G$ be the span at 46 from the issue to 27 through the return. On A the whole trip fits strictly inside 46[188,189]. On B it strictly contains 46[189,190]. **If the total trip duration repeats**, then

$$46[188,189]_A > G > 46[189,190]_B.$$

Equal prices for the two steps ending in the very same numbered payment from 27 fail. Even a clock pricing only the incoming peer and its directed ordinal cannot do this. If the steps instead last equally long, the trip must last longer on B. The difference could be in travel or in handling.

## Predict the difference of the hidden waits

Let $P$ be 46's interval from receiving payment 30 from 71 at 188 to paying 27. Use signed receipt differences. Each difference is local, so origins cancel.

* $M$ at 77 is the date of payment 31 from 50 minus the date of payment 23 from 100.
* $L$ at 46 is the date of payment 30 from 71 minus the date of payment 36 from 31.
* $Y$ at 46 is the date of payment 37 from 31 minus the date of payment 37 from 27.

Write $r>0$ for a common conversion of 77's intervals to 46 units. For an effective assignment in comparable units take the issue of payment 36 from 31 to 50 as a reference event. Let $W$ run from 46's receipt of payment 36 from 31 to that reference, $U$ from the reference to 77's receipt from 50, and $J$ from the reference to 46's next receipt from 31. Finally $V$ runs from 77's receipt from 100 to 46's receipt from 71. The latter compares two branches from 100. Observer 100 issues to 77 and then to 71, which pays 46. Signed differences here need no causal ordering across branches.

Subtracting dates gives

$$L=W+U+V-rM,\qquad Y=rM+J-U-V-G-P.$$

If $W+U+V$ repeats across openings, the two early comparisons force $r=(L_B-L_A)/(M_A-M_B)$. The denominator is strictly positive because 77 hears the two senders in opposite orders. This requires $L_B>L_A$. If $J-U-V-G$ also repeats, the later pair predicts

$$P_B-P_A=Y_A-Y_B-r(M_A-M_B).$$

Repeatable directed flights and the corresponding repeated local spans at 31, 50, 100, 71 and 27 suffice. Their signed stretches match. Equality of their physical durations is a separate test. Bounds on the two aggregate changes add directly to the error in the predicted wait difference after substituting for $r$. The prediction can be checked at 46 by dating the issue inside 188 to 189. By itself it leaves each absolute wait undetermined.

Counting only the displayed receipts gives $M=(1,-1)$, $L=(1,2)$ and $Y=(1,-1)$. It would require $r=1/2$ and $P_B-P_A=1$ in 46 units. Both waits are strictly inside one step. This rejects the joint assumptions on those count clocks.

## What the same books permit

The [replay](read.py) checks all 19,572 signed entries from the [two purchases](../orders.json.gz), seed 1477 on bounded Level 202 after 18[57], grants four and eleven. The following dates are **constructed consistency tests**. They keep the travel durations fixed on every payment, two units except sixteen between 12 and 27. They use no scheduler dates.

| Construction | $M_A,M_B$ | $L_A,L_B$ | $Y_A,Y_B$ | Predicted $P_B-P_A$ | Actual difference in this construction |
|---|---|---|---|---:|---:|
| Both aggregates repeat | 4, −4 | 44, 52 | 4, −4 | 0 | 0 |
| Move 27's whole response on B one unit later | 4, −4 | 44, 52 | 4, −5 | 1 | 1 |
| Move only the payment arriving at 27 on B | 4, −4 | 44, 52 | 4, −4 | 0 | 1 |

In the third construction just two dates change, the issue at 46 and its receipt at 27. **Every receipt date at 46 and 77 stays fixed.** The total trip at 46 shortens from 126 to 125 while the hidden wait grows. The second aggregate changes by one. A phase reading of 27[205,206] distinguishes this alternative from the first, even without reading 46's dispatch. This is the missing test before interpreting a change as propagation delay.

Run `python3 -IBS read.py`. The proof is retrospective on this pair.
