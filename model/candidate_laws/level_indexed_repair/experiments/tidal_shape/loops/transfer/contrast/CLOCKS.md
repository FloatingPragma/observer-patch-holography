# An earlier report predicts a return at two observers

**2a and 2b · Level-indexed repair v0.1 · bounded Level 202 · seed 1477.** At receipt 35, observer 106 has exactly the same ordered list of incoming and outgoing payments on **90 purchases**. Yet a mark carried to it from 77 predicts what it will hear about 143 three receipts later in all 90 cases. With the [specified contact delays](HANDLING.md), the same mark predicts two ratios, one on each reader's clock. An independent measurement of those durations, a spacetime metric and the final law remain open.

## A switch that a reader can detect

Use [the plan fixed before these purchases](TWO_CLOCKS.md) on opening B. For each of 45 pairs of buyers, make one purchase with a further unit at 50 and one with it at 71. Each comparison uses the same budget. Starting again from the [same settled cut](../../SOURCE.md), register 106 with 77, then 106 with 143 on a separate copy. Both registrations and both traversal orders give the same signed books for each purchase. These are matched replays. A single instrument that reads both sources at once is not assumed.

| Extra unit | Purchases | Mark of 77 at 106[35] | Predicted and received mark of 143 at 106[38] | Later mark of 143 at 106[46] |
|---|---:|---:|---:|---:|
| 50 | 45 | 61 | 17 | 24 |
| 71 | 45 | 60 | 18 | 23 |

Brackets count the named observer's own lifetime receipts. A mark gives the latest receipt number reported from the indicated source. The [reader](clocks.py) checks the marked deliveries against the matched payment predecessors. If the first mark is $m$, the forecast was $78-m$. Any deterministic rule using only the signed payment prefix at 106 through receipt 35 must give a single answer and can get at most 45 right. The mark separates all 90. The purchase instructions are withheld from the predictor. These are all the cases of this finite comparison. They give no error estimate on other preparations.

**The last column was found afterwards.** In every purchase with the extra unit at 50, receipt 24 of 143 lies in the payment past of receipt 46 at 106. With the unit at 71 it never does. Thus one can check which end of the comparison has heard of the other using a delivered report. This observation uses no time assigned to a payment.

## Two duration ratios from the same books

Let $[i,j]_u$ denote the interval from the close at receipt $i$ to the close at $j$ on reader $u$. Use a positive price for each directed contact, with separate signed adjustments for sending and receiving at different intake widths. Within one purchase require that all matched first-service arrows agree with dates satisfying those prices. Each tested interval has width one at both ends, with the same final payer. A stable offset for that payer cancels. Allow new prices on every purchase.

| Extra unit | $[26,46]_{106}/[26,27]_{106}$ | $[16,24]_{143}/[16,18]_{143}$ |
|---|---:|---:|
| 50 | $18/2$ | $10/3$ |
| 71 | $19/2$ | $11/3$ |

The full books give the two short intervals as $2R,3R$ and the long ones as $(79-m)R,(71-m)R$, where $R$ is the base round at 0 through 5 in that purchase. All 90 meet the four equalities. The input at 106[35] precedes both later endpoints in the payment order. The long intervals have already begun when the forecast is made.

**A local check removes the round at 0.** Retain only arrows among 31, 50, 73, 77, 102, 106, 139 and 143 with both ends in the union of the two payment pasts, including the endpoints themselves. Read the arrows retrospectively from the books. Let $D=[26,27]_{106}$. For each of the other three intervals $I$, subtract $nD$ from $2I$, where $n$ is its predicted price in rounds. Each difference reduces to zero by the loop equations on these eight readers alone. This calculation uses neither endpoint of $R$.

To check the implication, subtract the receiving adjustment from each date. Along a spanning tree, the new date differences are signed sums of contact prices and combined handling adjustments. Each remaining arrow equates two sums. A difference within the span of these equations vanishes on every compatible assignment. The [integer elimination](handling.py) checks this exactly. The full books also admit a strict solution with equal positive contact prices and zero adjustments. The check constructs dates for the intervening entries as well. This witness establishes consistency, without using it to choose a physical clock.

With just the arrows in 106's own payment past at 46, its local ratio is already forced on this eight-reader set. At 143's receipt 24, its own past on that set still leaves its ratio free. The reduced difference is nonzero. A small change along a null direction therefore changes that ratio while preserving the strict inequalities, since the finite strict solution has positive slack. This statement concerns the restricted equations. Further arrows can resolve the ambiguity. The two results are comparisons of books, without assuming that each observer already holds the other seven books.

A clock proportional to lifetime receipt count would give ratios 20 and 4, missing both columns. A test with independent clocks could distinguish the two settings at 106 with absolute ratio error below $1/4$, or at 143 with error below $1/6$, since the predictions differ by $1/2$ and $1/3$. Neither resolution has been measured here. Delays with memory of earlier traffic could also change the predictions.

## Can the first door set a clock?

On the [first fifty purchases](RETURNS.md) at ordinary priority, check three intervals at 106. This is a separate retrospective test. In each of the fifty, all six endpoints are single receipts from 77. With signed handling each interval costs $2R$ within that purchase.

| Start and end at 106 | First payee after start | First payee after end |
|---|---:|---:|
| 26 to 27 | 139 | 77 |
| 38 to 41 | 139 | 139 |
| 41 to 43 | 139 | 143 |

Suppose each start resets a clock from just the station, last payer, intake width and next door. Give it any autonomous evolution and one fixed final measurement. It receives no further inputs or information about which interval is being checked. Equal initial preparations and equal durations give one distribution over next payees. The three required answers are different. Their probabilities sum to at most one. **The worst success is at most one third**, attained by a uniform guess. This extends the question in the [three-level test](../../../../../openRSI/switch/transit/intake/dial/HAND.md) to arbitrary reset clocks on a different observer. A perfect autonomous prediction here needs at least three distinguishable preparations even inside this one launch sector. Continuous running with retained memory, a clock driven by incoming payments or different duration assignments are separate hypotheses. The test does not identify any gateway with proper time.

[Counting receipt groups at 50](TICKS.md) gives both ratios from marks on the two paths. This also tests what happens on doubling a single buyer. Giving both units to 71 breaks the forecast from 77 while retaining the two endpoint counts.

[The middle stop at 233](MIDDLE.md) tests whether an identical signed book determines a duration fraction and how far its calibration can drift.

## How a detour defeats another clock proposal

The [earlier comparison](OFFSETS.md) used the change in 54's mark at 79 to predict the length of a return. Keep the same opening B and the transfer from 46 to 14. With these extra grants the observed marks at 79's receipts 29, 30 and 31 give the following control. Register 79 with 54 and with 52 on matched copies.

| Extra grants | 54 | 52 | Matched path from 79[29] to 79[31] | Conditional price |
|---|---|---|---|---:|
| 29, 50 | 53, 53, 56 | 49, 49, 52 | 79–110–79–52–33–52–79 | $3R$ |
| 29, 29, 50 | 53, 53, 56 | 49, 49, 52 | 79–110–79–52–35–52–33–52–79 | $4R$ |
| 29, 29, 29 | 54, 54, 56 | 49, 49, 52 | 79–110–79–52–33–52–79 | $3R$ |
| 0, 12 | 53, 53, 57 | 49, 49, 52 | 79–110–79–52–33–54–33–52–79 | $4R$ |

The first two rows agree even on both triples of marks. A visit to 35 lengthens the return without changing either triple. A visit to 54 in the fourth row leaves a different report. The finite success on the earlier menu stands. Neither triple, even taken together with the other, measures the duration on this larger menu.

## Replay

Run **python -IBS clocks.py** here to replay the [orders and registrations](clocks.json.gz) from the signed cut and check the claims. Run **python -IB clock_native.py** with the native dependencies for both acquisition orders from preparation through settlement. The [acquisition](clock_native.py) checks the opening and retains the actual delivered marks. The second program checks the uncompressed bytes against the archive. The first checks their digest.
