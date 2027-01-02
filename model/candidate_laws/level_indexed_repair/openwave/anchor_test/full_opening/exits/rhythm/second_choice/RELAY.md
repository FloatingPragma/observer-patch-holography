# What 4511 can predict before 4300 receives again

**2a and 2b · OW-03 calibration, OW-26 and OW-27.** On the same 467 releases as the [first response experiment](../../../../../../openRSI/thermal/shells/FIRST_RESPONSE.md), 4511 has a local reading before two distant payment sequences diverge. It can predict their entire order in a specified interval. On 21 matched releases it also predicts which side of a threshold a proposed clock ratio falls on. The order is recorded. The ratio is conditional on the clock family.

[Exact replay](relay.py) · [Three clocks](THREE_CLOCKS.md) · [Recorded chains](../../../../../../openRSI/thermal/shells/common_rates.json.gz) · [Probe proposal](../../../../../../openRSI/thermal/shells/SPLIT_SCAN.md)

## One reading on the unchanged trial

Use bounded Level 202, opening 1477, placement zero and stock one. Clear 8,192 each at 732 and 2124 together. Release one unit on a fresh copy away from A = 5170, B = 4720 and C = 4300. Keep C's first new receipt at credit 371 if it comes from 4095. C pays M = 4511 next. At this delivery M can read its own credit. It started at 316.

| M's credit when C pays it | Later receipts at A and B before C reaches 373 | Releases | If C reaches 374, receipts at each of A and B strictly between 373 and 374 |
|---|---|---:|---|
| 317 | B, B, A, A, A, B | 302 | Zero on all 6 |
| 319 | None | 165 | Three on all 16 |

The payment chain identifies the original records to compare. The first prediction uses no waiting time, extra grant or launch label. C and M must compare which trials meet the first-payer condition. Without it, on 17 releases C first hears from 4097 and M also reads 317, yet C never reaches 373 on this release. M alone cannot infer eligibility. The final column is conditional on a later receipt.

The [first response experiment](../../../../../../openRSI/thermal/shells/FIRST_RESPONSE.md#without-changing-any-payment) established the relay distinction and the excursion in the long gap. On a matched copy C can also ask locally. Fund C once just after its first issue. Its next posting is an issue for 317 and a receipt for 319, verified for both priorities. This changes the continuation. We compare the clock ratio on **untouched** copies only.

## A ratio that separates all 21 matching histories

Among the 43 archived packet trials, keep the releases giving C the same first incoming packet as 3892. At either priority the same 21 releases match even on C's **whole** signed book and every incoming packet. Five give 317 at M and sixteen give 319. These are retrospective comparisons. M returns the payment to C at its own credit 319 in both cases. On 3894 M took two further receipts before returning it. On 3892 it returned it at once. C's packets alone do not disclose that difference.

Let U be C's interval from 371 to 373 and T from 373 to 374. These endpoints are the [three-mark test](../../../../../../openRSI/thermal/shells/SPLIT_SCAN.md). For any [jointly consistent three-observer profiles](THREE_CLOCKS.md#when-do-all-three-observers-agree) respecting the order on the other 499 releases, with arbitrary contact reach, the following bounds hold.

| M reads | Prediction at C |
|---|---|
| 317 | $T/U\le 66/25$ |
| 319 | $T/U>9/2$ |

For 317, check $25T\le66U$ separately on every uniform ball about C. For 319 all U counts agree and each T count is at least the corresponding one on 4093. For that release the reader sums eight strict order cycles from five other launches, 148, 4095, 5166, 5393 and 5632. For every coefficient of the three profiles, this positive sum is bounded above by $199711860(2T-9U)$. Thus the ratio can be compared to **17/5** even with independent errors of up to 12% in each interval. Indeed $(66/25)(112/88)<17/5<(9/2)(88/112)$. The clock examples already fit all 520 chains.

## What a binary probe would have to read

The [three averages](../../../../../../openRSI/thermal/shells/SPLIT_SCAN.md#predict-a-third-probability) give a second way to test the split. Assume the proposed autonomous probe with additive exposure and unchanged payments. Write $p,q,r$ for the early, late and combined mean yes probabilities in that experiment, at fixed release. For $p\ne q$ the predicted fraction $(r-p)/(q-p)=T/(T+U)$ is at most $66/91$ on 317 and above $9/11$ on 319. Compare it with $17/22$.

This test tolerates absolute errors at most $e$ in each mean whenever the **measured** contrast exceeds $46e$. The true contrast then exceeds $44e$ and keeps the measured sign. Each predicted fraction differs from the threshold by at least $1/22$. Consequently the true residual $r-(5p+17q)/22$ has magnitude above $2e$, enough to keep its sign. These error allowances concern the probe probabilities separately from the earlier interval errors. The physical exposure control and a nonzero contrast are still premises.

## How much depends on the choice of clock?

Give each directed payment its own fixed positive duration, allowing an overall scale per release. This alternative supplies a consistent ordering by adding the durations along a chain. Compare a release marked 317 with one marked 319. There are 80 such pairs. Every U on the 317 side strictly contains the directed payment counts of the opposite U.

* For **12 pairs** the counts in T on the 317 side are contained in those on the 319 side. Every directed pricing therefore makes the ratio smaller on the 317 side.
* For **68 pairs** the sign can reverse. Unit costs give the smaller ratio on the 317 side. For each pair choose a directed contact in excess in its T and price that contact and C to M at 10,000 each, keeping every other cost one. The reader verifies the reversal using the same prices on both releases. This gives a separate counterexample per pair.

Thus M predicts an actual ordered record and separates the ratios for the stated profiles. It cannot establish those profiles from order alone. An independent probe at C sensitive to U and T could test the clock prediction. Neither a calibrated proper time nor a free particle frequency has been inferred.

Run `python3 -IBS relay.py` in this directory.
