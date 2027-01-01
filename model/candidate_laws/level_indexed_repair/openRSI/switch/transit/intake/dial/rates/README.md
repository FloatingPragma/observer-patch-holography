# Comparing clocks during one purchase

**2a and 2b · bounded Level 202 · seed 1477 · q97.** Can observer 4 tell how long it waited from receipt 10 to 11 compared with 7 to 8? On moved A the ratio would be **10**, on B **9**. The original records suffice under two timing assumptions below. We used no later grant and carried no delay or rate between purchases.

Across five purchases these assumptions determine **every within-observer ratio of intake intervals**. Of 18,075 consecutive intervals, 22 still have an undetermined length relative to the reference round. Each belongs to an observer with only two stops in the test. Those observers have no second interval for a local ratio. Comparisons between observers can still distinguish physically different accounts.

[Preparation and five signed books](../../CLOCK.md#what-was-measured) · [Earlier calibration by a later intervention](../fork/README.md) · [Exact replay](check.py) · [Intervals and independent comparisons](rates.json.gz)

## What the observers can compare

Start after observer 18's credit 57. Use both receiving priorities of 27. The three numbered purchases add one unit to moved A at the named buyer. Use the [same intake closes and first-service matches](../fork/PROOF.md#from-local-matches-to-duration-ratios). Each stop is the last receipt in an eligible intake. Trace a payment from a sender's stop to the stop containing the matching receipt. Call this one handoff.

At each of 186's stops 4, 5, 7 and 8, trace back exactly **21 handoffs** to 67. At each stop that reaches 67 this way, all such paths name the same source stop. On A these four source receipts are **62, 72, 94, 95**. On B they are **62, 72, 95, 97**. On the first timing assumption alone, the first pair at 67 spans five rounds and the second one round in every purchase. Counting the differences in receipt numbers would miss this.

These are comparisons of matched books. The native latest report from 67 at 186[7] and 186[8] is 98 both times on A and its three additions. It advances from 97 to 98 on B. Keeping a specified handoff count live would need a different reader. No handoff count is elapsed time.

## Two timing assumptions

1. **Repeated directed delays.** Within one purchase let each directed contact have one positive duration between matched closes, including handling. Allow individual origins and constant positive conversions of local units. Use the return on 0–5 as unit R. The [old path equations](../cycles/README.md#why-the-list-is-minimal) already determine all intervals of 67. They leave the target at 4 free.
2. **Stable relative rate.** Compare a pair of reports of a calibrated source that reach a receiver after the same number of handoffs. If the source interval is n rounds, let the receiver's interval be k times n. Leave k positive and unknown for this source and receiver. Use the same k for all such pairs, even if a different pair uses a different number of handoffs. The origins cancel. Delivery ages may change, but only in ways preserving these ratios.

For example, if two pairs span n and m at the source and X and Y at the receiver, impose mX = nY. This is a constraint on the physical interpretation of the records. Different routes of equal length can have different waits. The books supply the pairs and do not establish the rate assumption.

## What follows without fitting the target ratios

Use 67 first, omitting all rate equations at **4, 110 and 186**. This determines all intervals at 3. Then use 3 only at 280 and 321. The table lists independent rate equations added at each stage. The final columns give the interval [10,11] divided by [7,8] at 4 and [28,29] divided by [21,22] at 110.

| Purchase | Gaps | Free before | From 67 | From 3 | Free after | At 4 | At 110 |
|---|---:|---:|---:|---:|---:|---:|---:|
| A | 3,616 | 713 | 95 | 1 | 5 | 10 | 39 |
| +0 | 3,629 | 629 | 92 | 2 | 4 | 9 | 27 |
| +5 | 3,618 | 620 | 95 | 0 | 4 | 10 | 28 |
| +14 | 3,626 | 577 | 91 | 2 | 4 | 10 | 31 |
| B | 3,586 | 687 | 92 | 1 | 5 | 9 | 36 |

At 186 the corresponding [four-stop ratio](../returns/README.md) is five throughout, already fixed by the first assumption. At 4, reports from 67 at depth 21 span the ratios above in rounds. These are internal checks on known books. The matching equations include the payments of all three receivers. The held comparisons and the source readings share those records. No independent physical duration was used for validation.

Each purchase has 207 observers with a stop. There are 171 observers with at least three stops on each of A and B, 172 on each addition. The remaining undetermined intervals are at 192, 284, 376 and 378, plus 321 on A and B.

## Why recalibrating a second source matters

On A, looking backwards from 280, count every source with paths of equal length to the two stops. Count it as calibrated if any such pair of source stops has a duration fixed by the first assumption.

| Stops at 280 | Sources on A | Calibrated | Sources on B | Calibrated |
|---|---:|---:|---:|---:|
| 2 and 3 | 92 | 89 | 89 | 86 |
| 2 and 4 | 33 | 0 | 33 | 0 |
| 3 and 4 | 32 | 0 | 31 | 0 |

Thus even pooling all initially calibrated pairs yields no second interval here. Give every direction 10,000 units. Add one to 231→280 and subtract one from 280→233, or reverse both signs. Only the date of 280[3] changes among the closes. Both assignments preserve strict order throughout the signed books. This changes the local ratio, and every comparison using only initially fixed source intervals can still hold with its own rate. A second stage is necessary **for this procedure**.

After the first stage, observer 3's intervals [135,142] and [115,164] on A span 5 and 98 rounds. Their reports reach 280[2,3] at depth 43 and 280[3,4] at depth 79. The rate assumption therefore predicts 5/98 for the ratio at 280, with no chosen value of k.

## Controls and limits

* Omit 233 too on A and B. The sum [3,5] there stays ten rounds. The split into six and four is free again. This is the only remaining local ambiguity among readers with at least three stops.
* Starting at 10,000 units per direction on A and B, add one to 1→4 and subtract one from 4→1, or reverse both. All two-way durations and the depth-21 reports stay unchanged. The duration at 4 from 10 to 11 changes by one unit in opposite directions. This exposes the extra force of the relative-rate premise.
* A clock that reads only how many new receipts it learned from each writer and is nondecreasing in each increment fails. On A, 23 learns 1, 3, 1 from 23, 40, 65 during [87,88] and 1, 2, 1 during [105,106]. Every other increment vanishes. The first assumption gives one round then two. The replay checks an analogous reversal at 14 on B. A clock with memory or access to the order of arrivals lies outside this test.

Run `python3 -IBS check.py` here. At each depth the replay uses adjacent available pairs at each receiver. Adding consecutive intervals gives all other pairs at that depth. Duplicate pairs have the same source duration by the equal-price witness. The replay checks that witness on the complete strict order, then eliminates exact linear equations on the directed delays. Any remaining direction admits sufficiently small perturbations of both signs because all order and positivity constraints are strict. Each stored basis row gives a source and two lists of receiver, local endpoints, depth, source endpoints and source duration in rounds. A null interval in the archive remains free.

The next physical test is a rate comparison using a separately calibrated observer process. Equal handoff counts and the existence of an equal-delay fit cannot supply that evidence. This leaves proper time, propagation apart from handling and a gravity interpretation open.
