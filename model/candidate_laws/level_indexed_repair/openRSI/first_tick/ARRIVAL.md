# When 8 can warn 19 of a short gap

**2a and 2b · Level 202, opening 1486.** In the [64 matched triples](DEVICE.md), 19 has the same signed entries and the same delivered marks from 40 through receipt 43. Yet the next gap takes one outgoing triple on spacing 2 and two triples on spacings 3 and 4. Observer 8 can already predict which will occur before making payment 43. Its own entry 253 is an issue to 3 in the first case and a receipt otherwise. The payment leaves 8 after **128 or 127 receipts**, respectively. The preceding payment left after 124 in both cases.

A comparison of the two books after the trial verifies this prediction. For the prediction to be available to 19 at receipt 43, the apparatus must convey that difference. A clock field from 40 leaves it unresolved.

[Archive reader](arrival.py) · [The 704 preparations](../phase_marks/FIVE.md) · [Single-device control](DEVICE.md)

## Comparing two specified schedules

This is a retrospective test. Keep the priority, shift s, route, command and all three probe choices fixed. Compare two specified schedules in the same panel. Choose k from the pair before examining their answers. Use k equal to the earlier scheduled fourth tick, where a tick means a gap with one outgoing triple at 19. In the regular panels the predicted index is 39 + 2s + 2n for spacing n. The uneven schedules 0 and 1 have indices 43 + 2s and 49 + 2s.

Count signed entries from one, including each individual issue and receipt. Observer 8 counts payments to 19. Observer 19 counts the matching receipts from 8. Neither needs a conversion between their clocks.

| Reading | Earlier schedule | Later schedule |
|---|---:|---:|
| 8’s signed entry 6k − 5 | Issue to 3 | Receipt |
| Length through 8’s kth payment to 19 | 6k − 1 | 6k − 2 |
| Receipts at 8 through the previous payment | 3k − 5 | 3k − 5 |
| Receipts at 8 through payment k | 3k − 1 | 3k − 2 |
| Signed entries at 19 through receipt k | 7k − 6 | 7k − 6 |
| Entry 7k − 2 at 19 | Receipt from 8 | First issue of another triple |
| Triples in gap k at 19 | 1 | 2 |

The incoming count at 8 thus increases by four or three. The kth issue to 19 is 8’s 3kth outgoing entry, by its repeating order of payments to 21, 3 and 19. Subtracting 3k from the book length gives the count. In both arms 8 has received exactly 2k − 2 payments from 19 by then. Even that sponsor count does not distinguish the arms.

The books of 8 first differ at the entry in the first row. The earlier schedule grants 8 one unit after entry 6k − 7, when the later one does not. Both then issue to 21. The extra issue to 3 before another receipt is the distinguishing reading. The grant is an external intervention. Including grant records as well as signed contacts allows 8 to distinguish the two sooner.

## Why this receipt is the first opportunity

Use only local order and issue before matching receipt. For a prefix at 19 include the matching issues for every receipt, take the resulting local prefixes at the payers and repeat until no prefix grows. This is the entire past within the eight signed books. A collector receives outgoing payments but never sends a return. The extra grants are also checked wherever the granted buyer makes a subsequent entry in that past. Preannounced schedules are withheld from the detector.

Just before receipt k, **every** one of these eight prefixes agrees across the pair, including the relevant grants. No deterministic reading of these data can distinguish the two settings. At receipt k the newly included issue at 8 distinguishes them. Observer 19’s own signed entries still agree through position 7k − 3, including the next triple. The earlier and later outcomes first differ one entry further on.

For a clock source j, project the largest credit from j that the local carrying rule can convey. It equals the number of receipts at j in this past. This follows by induction because each receipt takes the maximum over the receiving prefix and the prefix carried by the matching issue, and a source stamps its own next receipt. At receipt k the difference, early minus late, is +1 at 8 and +2 at 3. At 10 the difference is +1 in 272 comparisons and zero in 272. It vanishes at 19, 21, 38, 23 and 40. These are alternatives for the source of a report. The calculation makes no assumption that 19 simultaneously has those clocks or that each placement is available to the native reader.

## Scope and replay

Run `python3 -IBS arrival.py` here. The reader checks 384 regular comparisons, 32 further ones and 128 uneven ones on the 704 archived settings. In the triples a setting enters two comparisons. No independence or outcome probability is inferred. At shift zero, spacing 3 versus 4 first separates at 8’s entry 265, before payment 45. It remains ambiguous at payment 43 even with 8’s incoming count.

The rule distinguishes the earlier of two named schedules. An unconditional interpretation fails a control. On all 128 staggered trials of uneven schedule 1, apply the same entry test at their own fourth tick 49 + 2s. Observer 8 records a receipt despite the short gap. Those trials obey the comparison in the table at the earlier index 43 + 2s. A calibrated duration for either gap remains open.
