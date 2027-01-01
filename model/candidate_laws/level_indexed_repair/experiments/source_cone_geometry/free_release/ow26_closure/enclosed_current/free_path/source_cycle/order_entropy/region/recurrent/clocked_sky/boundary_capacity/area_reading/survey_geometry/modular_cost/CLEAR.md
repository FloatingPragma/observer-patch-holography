# Can two observers tell when the payment clears?

**2a and 2b · OPH-09 and OPH-15 · OW-26 calibration.** Before launching from 2 to 7, read the last two answers. **Yes then no** means this payment reaches 0. All other pairs miss. Observer 0 can recover even the intervening launches that never appear in its book. When 0 pays 7 back, three of its last seven receipt origins predict whether the reply will reach 2 before 2 next spends.

The timing prediction requires continued supply. On the final launch we found **two identical records through the prediction with opposite answers**. An earlier issue at 25 separates them.

[Reader](clear.py) · [Original books](entries.json.gz) · [Matched final launches](last.json.gz) · [One deposit and the spacing proof](ENTRIES.md) · [The admission question on four homes](../../../../../../../../../../../../../../../openRSI/shared_entropy/ADMISSION.md)

## Which launches reach 0?

Use both the five homes and the four without 38 in the [same Level 2 release](ENTRIES.md#what-the-observers-compare). Keep the 10,800 units at 12 in both. The labels, doors and load are unchanged upstream. Call an issue from 2 to 7 a launch. Its answer is one if 7 sends back to 2 before the next launch, zero otherwise. Use the cleared end to read the very last answer. Each launch clears before the next by the ten-visit bound. The bound uses the service rule and preparation. A service visit is a step in that proof.

The next three possible recipients at 7 cycle through 2, the collector X and 0. When 7 pays 0, the trip either ends inside at an outlet to X or sends a payment back through 7 to 2. In the latter case the very next launch goes to X at 7. In the former case the next two go to 2 and X. Hence from a launch reaching 0 up to but excluding the next one reaching 0, observer 2 records exactly one of two words.

| What 0 records between successive intakes from 7, including the first intake | Answers at 2 | Blocks on the twelve banks |
|---|---:|---:|
| 0 pays 7 | 10 | 1,214 |
| 0 never pays 7 | 010 | 1,594 |

Every 1 ends with 7 paying 2, so 10 leaves 7 ready to pay 0. Conversely every new payment to 0 follows the direct exit to X at 7. That exit follows a 1 whenever two earlier answers exist. This proves the two-bit forecast including the opening transient. A zero alone can precede either a direct payment to 2 or a visit to 0.

Observer 0 reads each block after its next receipt from 7, without a record from 2. The two observers can match a common visit at 7 by ticket ordinals, then compare in order. These blocks omit the two incomplete ends. All **7,220** launches with two earlier answers passed the test, including 2,812 reaching 0. The replay uses both inlet orders at seeds 1477, 1901 and 2026.

For the 2,818 nonfinal trips returning to 2, their terminal issue, the receipt and the next launch are ordered by delivery and local book order alone. The 4,414 trips ending at X have no such path. From their last issue the only way back to 2 in the shared records is through a later trip, which already needs the next launch. Conversely the launch cannot precede the last issue by a chain of tickets, since the service proof places it later. Thus the terminal issue and next launch are incomparable by those order relations alone. The service proof closes the gap on the specified release.

## When does 2 spend again?

Now include issues to the collector. Call a reply **late** if 2 pays X after launching but before receiving that reply. On a returning trip with a further launch still to come, the test is exact.

| Issues from the first at 7 through the reply from 7 | Reply relative to spending at 2 | Count |
|---|---|---:|
| 1 | Before | 1,602 |
| 3 | Before | 790 |
| 5 | Before | 236 |
| 7 | After | 166 |
| 9 | After | 24 |

**Why five?** Set the launch visit to index 0. If the preceding trip had replied, 7 would now pay X. Thus 7 did not fund 2 at $-1$ or $-3$, using the spacing bound for still older trips. There was just one issue at 2 at visit 0, funded by 25 at $-1$. That payment had to end 25's visit. Otherwise 25 paid 2 and then 12, needing a payment from 2 at $-2$. This would require 25 to pay 2 at $-3$, impossible since 25 makes at most two issues per visit and started $-1$ by paying 2.

Starting now, 25 must issue to 12, X and 2 before 2 receives from it again. Its first three receipts must come from 12. Indeed 2's next issue goes to X, and the current trip can give 2 only one receipt. Until 25 pays 2 again, that one receipt cannot take 2 past X.

In fact 12 pays 25 at visits 0, 2 and 4. To make the next launch, 2 must pay X, 25 and 7. It needs at least two new payments from 25. That requires six issues at 25, at least five of them funded by 12. If 12 misses any of its first three opportunities it then has no surplus, since an unspent surplus would require a full turn including payment to 25. It has sent at most twice. Before the sixth issue of 25 it can receive at most two more units from 25. Even sending both would give at most four. This proves the claim.

So 25 pays 2 at index 5. A reply by that visit enters the book before the next issue even if both receipts arrive together. A later reply arrives after 2 spends to X at index 6. These are indices in the service proof. The observed comparison uses just the order of receipt and issue at 2.

## What the two observers can forecast

Consider continued entries on the recurrent cycles. Observer 0 is about to pay 7. Include the receipt it is answering. **Predict late if and only if the latest sender is 33 and either the preceding sender is 65 or the seventh from the end is 33.** This one rule covers both apertures. The two suffixes 777777A and A77777A with A denoting 33 give opposite answers. Even any two fixed positions in the last seven can leave a choice. Without 38, the last two senders suffice.

The reader verifies this by taking the signed receipts on every returning route in every cycle. For comparison, at launch 2 can predict both the answer and whether a late reply occurs. It needs the following numbers of previous yes or no answers. Each threshold is sharp even for the late indicator alone, counting a missing reply as zero.

| Which apparatus is known at 2? | Sufficient past |
|---|---:|
| With 38 | 58 |
| Without 38, cycle unspecified | 17 |
| Either, with the choice withheld | 66 |

Group equal past words across all phases in scope. At the displayed depth both outputs agree throughout each group. At one fewer each output fails in some group. These are minima for the indicated suffixes. The two-bit question about reaching 0 is much easier.

On the twelve banks skip 74 launches at 2 and 30 receipts at 0, then check the rule through the penultimate launch. At 2 there are 6,344 tests, 170 late. At 0 there are 1,096 tests at the issues back to 7, 174 late. Each clock starts its own count. At least 400 launches are guaranteed by the initial funding. Thus the first 399 can be identified prospectively at 2 as nonfinal. Testing other nonfinal entries uses the fact of continuation.

## Two identical prefixes with opposite answers

On the four-home arm at seed 2026 the final seven-issue trip returns **before** 2 pays X. Having seen this exception and explored the upstream doors, we tested two further standard seeds. Both again place exactly 10,800 extra units at 12. In order 12, 25, 2, 0, 7, 33, 65 their opening doors are 2212112 and 2112112. Only 25 changes.

The four inside books are byte-identical between seeds. At 2 all **3,620** signed entries through its 604th and final launch agree. The last trip visits 7, 0, 65, 0, 33, 0, 7 in both. Here are all remaining entries at 2.

| Seed | Next records at 2 in order |
|---|---|
| 404 | Receive from 25, pay X, receive from 7, pay 25 |
| 2262 | Receive from 7, pay X |

This comparison holds separately for each inlet order and both traversal orders. Thus even sharing the complete inside books with 2 through launch cannot always determine the order of the reply and the next issue. One additional bit suffices for this pair. Did 25's first issue pay 2? Its second signed entry answers yes at 404 and no at 2262. The comparison uses an earlier local record, with no assumption it has already reached 2.

Run `python3 -IBS clear.py` to verify the records independently and `python -IB clear.py --acquire` in the native environment to regenerate both archives. These are predictions of receipt order and clearance for the same funding rule. Physical elapsed times, areas and free acceleration require further comparisons.
