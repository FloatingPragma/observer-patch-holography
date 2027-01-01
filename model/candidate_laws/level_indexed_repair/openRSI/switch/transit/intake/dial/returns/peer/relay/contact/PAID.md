# Three returns to 170 identify what happened at 96

**2a and 2b · bounded Level 202 · q97 · seed 1477.** In 296 [matched purchases](REPORTS.md#what-each-observer-has), observer 170 can tell from its own book whether all three [transfers from 131 to 96](BRIDGE.md#follow-the-payments) qualify. **They do exactly when the first returns to 170 have gap ratio $13/2$.** This separates 277 complete comparisons from 19 others. The test was found retrospectively. It uses the same two menus, including their overlap.

## What 170 reads

Count after the purchase on opening A. At 170 take the second, third and eighth receipts from 135. Call them $B_2,B_3,B_8$. On each match the next entry pays 131. For each such payment take the first subsequent receipt at 170 from 131. The only inputs are the signed entries at 170. For three dates $a<b<c$ write $q=(c-b)/(b-a)$.

| Purchases | Return entries at 170 | Lifetime credits at return | $q$ on either counter | All three transfers qualify |
|---:|---|---|---|---|
| 277 | 11, 15, 41 | 22, 24, 37 | $13/2$ | Yes |
| 9 | 11, 15, 37 | 22, 24, 35 | $11/2$ | No |
| 4 | 7, 13, 37 | 20, 23, 35 | 4 | No |
| 4 | 7, 15, 37 | 20, 24, 35 | $11/4$ | No |
| 2 | 11, 15, 43 | 22, 24, 38 | 7 | No |

Check after disclosure. Match each issue to the receipt of the same ordinal on the directed contact. At 131 the three payments from 170 arrive at $A_1,A_2,A_6$, its first, second and sixth receipts from 170. On all 296 trials the first issue back after each A is precisely the one received at the return selected by 170. This check excludes an earlier payment still on the way. To score the independent comparison, each A must close an intake, its first issue must go to 96 and that payment must close the receiving intake at 96. The 26 other purchases outside the initial matches are unscored.

## Two different clock hypotheses

On the 277 complete triples the B readings are credits 20, 23, 35 and entries 6, 12, 36. The issues to 131 are entries 7, 13, 37 on those same credits. These give $q=4$. Returns give $q=13/2$. Each ratio survives any fixed nonzero nonnegative mixture of the two counters.

Suppose that on this purchase the indicated counter at 170 measures elapsed time up to a positive affine conversion. Compare with the three A dates in compatible units. If the three delays from A to return at 170 are equal, **the A ratio must be $13/2$**. Equal delays from B to A would instead give **4**. Subtract consecutive dates to see both implications. The two delay assumptions cannot hold together on that counter. The round trips themselves vary, spanning 2, 1, 2 credits or 4, 2, 4 signed entries from issue to return.

The return delay includes work at 131. After each A the next three issues go to 96, 168 and 170 in that order. Before the issue to 170 the intervening receipt counts are $(1,2,2)$ on 252 purchases. The other 25 give $(1,3,1)$, $(1,3,2)$, $(1,2,3)$ or $(1,2,1)$. A constant time from A to return is an extra hypothesis.

**Control using [short waits](WAITING.md#what-the-observers-compare).** On 275 purchases each issue back is first after a *later* intake close at 131 and each return has one subsequent payer, 135, before the intake closes at 170. On S139 and D139 the middle issue back is second and that receipt closes its own intake. Short waits compare delays from those later sending closes to the receiving closes.

For the base, S33 and S54 the three receiving closes following the returns are credits 23, 25, 38, entries 12, 16, 42. Both counters still give $13/2$. Let $g_1,g_2$ denote the two elapsed B gaps. Exact elimination on the eleven short-wait books gives

$$
g_2=13g_1/2,\qquad
T_{170}(25)-T_{170}(23)=3g_1/2,\qquad
T_{170}(38)-T_{170}(25)=g_2.
$$

Thus those equations predict **$13/3$** at the three receiving closes. They are [feasible on these books](THIRD.md#why-two-equalities-fail). The agreement of a native return ratio with their prediction for B does not validate the same counter as elapsed time across the two triples.

## Can both neighbours date the same three A events?

For each A at 131 let each neighbour take its last issue whose receipt is at or before A, and the receipt of the first issue back after A. Use the midpoint of each pair of readings as the neighbour’s date for A. This is a proposed convention. It needs a timing argument for the two legs and for handling to give the actual A dates. At 170 the midpoint ratio is 5 on either counter.

| Trials | 96 sends, entries | 96 sends, credits | 96 receives, entries | 96 receives, credits | Midpoint $q$ on entries | Midpoint $q$ on credits |
|---:|---|---|---|---|---|---|
| 256 | 18, 24, 66 | 50, 53, 74 | 22, 31, 73 | 53, 58, 79 | $28/5$ | $21/4$ |
| 17 | 18, 24, 72 | 50, 53, 77 | 22, 31, 74 | 53, 58, 79 | $91/15$ | $45/8$ |
| 4 | 19, 25, 72 | 51, 54, 77 | 24, 31, 74 | 54, 58, 79 | $90/13$ | $44/7$ |

Every midpoint ratio at 96 exceeds 5. For a nonnegative mixture it lies between the two tabulated ratios since the first gaps are positive. No positive affine conversion can reconcile the two observers’ midpoint dates even on one triple.

Allow each observer fixed nonnegative weights on its four columns of send and return readings, with at least one positive weight per observer. This allows asymmetry. No such pair agrees across all 277 purchases, even allowing new origins and units per purchase. At 170 the inputs stay constant. At 96 the first two rows agree on the first two dates, and three of the four final readings increase. Equality of the ratios forces weight only on the receipt credits. Those give $21/5$ in the first row and $21/4$ in the third.

The [affine comparison criterion](../../../../../../../../../../../../Lean/Time/ClockComparison.lean#L164) compares readings assigned to **the same events**. Here the A events are matched. Assigning their dates from the two neighbours’ distinct records is the physical step to justify. The [synthesis](../../../../../../../../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1653-L1668) asks for an independently calibrated clock. No handling time, free flight or proper-time unit has been measured by these returns alone.

Run `python3 -IBS paid.py` here for the [exact replay](paid.py). It reads the existing [S and D archives](REPORTS.md#reproduction).
