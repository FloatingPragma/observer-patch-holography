# Can 14 predict the flight and the work before either is measured?

**2a and 2b · OW-03/30.** Observer 14 reads the first 80 signs on its own book. A match to one of four earlier records predicts later pulse dates at 11 and 18, the interval containing the whole passage and the minimum bid count for a separate job. **Seven of 1,483 starts qualify.** In 28 new releases of those starts all 128 marked passages and all 28 job prices agree. The test makes no forecast for the other starts.

[Forecast before the new loads](https://github.com/FloatingPragma/observer-patch-holography/blob/ab95719859563a34ddad227fa21cbc26724c7b3d/model/candidate_laws/level_indexed_repair/openwave/anchor_test/full_opening/exits/rhythm/frequency/third/forecast/PLAN.md) · [Recorded payments](books.json.gz) · [Independent calculation](read.py) · [Native acquisition](acquire.py)

## What 14 reads

On complete Level 0 opening 1744, stock four and placement 1, clear zero, one or two single grants separately at any of 38 workers. Repetition is allowed. Give 1 either 288 or 450 units. Give 0 exactly 288 when its new receipts first reach or pass two. No further grants before clearance. Count from the release at 1. Observer 14 keeps just receipt or issue at each position, ignoring contacts and clock reports.

Compare with the first 80 signs at 14 on the [earlier 240 each](../../records.json.gz) runs for blank, 34, 37 and the ordered pair 34 then 37. The timing tests below use the [same detectors](../../README.md). Neither the later readings nor the actual start label enters the lookup. The templates were selected using the pilot including the pair. Changing the amounts tests transfer within that design.

| Template | Starts matching it, in admission order | Posts at 11 | Payment numbers 11 → 18 | Issues at 18 | Ticks at 14 | Bids needed | Probe receipts at 13, 16 without bidding |
|---|---|---|---|---|---|---|---|
| Blank | Blank | — | — | — | — | 2 | 0, 0 |
| 34 | 34 | 323 | 54 | 127 | 43 | 1 | 2, 0 |
| 37 | 37 or either order of 33 and 37 | 308 | 51 | 121 | 41 | 1 | 0, 0 |
| Pair | Either order of 34 and 37 | 308, 323 | 51, 54 | 121, 127 | 41, 43 | 0 | 3, 3 |

The columns repeat three more times with increments of 30, 5, 12 and 4 for posts, payment numbers, issues and ticks. The blank is quiet throughout these windows. The count at 14 uses **payments to 11**, one of its three contacts. This differs from the [earlier clock counting payments to 13](../README.md).

For example, suppose 14 recognizes the pair. It predicts that both the mark at posting 308 on 11's book and receipt of the 51st payment from 11 on 18's book will fall after its 41st payment to 11 and before its 42nd. On the next pulse the two will both be between payments 43 and 44. This brackets the passage using events, regardless of how long the messages wait. The checker follows local order and each paid issue to its corresponding receipt. Posting 80 at 14 precedes the measurement windows by those links. The forecast is an inference on the books. No extra prediction message was inserted.

## Independent checks and a near miss

After clearance, release one probe at 26. Both 13 and 16 must each receive at least three payments on that probe. The checker counts what they actually receive and separately finds the least number of extra grants that would have to clear beforehand. It tests shorter lists by [order independence](../../../../../../../charge/coverage/all_sites/README.md). The blank costs two bids. One saved bid on the 34 template corresponds to one pulse per four ticks. The pair saves two and gives a pulse every two ticks. Two interleaved singles remain an explanation. Neither the tick duration nor an action scale was measured.

**One fewer sign fails.** Start with 23 and 34 in either order. The first 79 signs are the pair's. The first pulse again arrives after 121 issues at 18. The next arrives at 133 instead of 127, the first arrival admits either 41 or 42 ticks at 14, and the job needs one bid. Without bids the probe gives 2 and 0. All eight rival runs reproduced these differences. This is a lower bound for distinguishing these cases from a prefix of signs at 14.

**Coverage.** The exact enumeration groups permutations because complete preparatory clearances leave the same next doors and only 1 has an initial surplus at launch. Priority can reorder receipts within an intake while preserving the signs. The checker retains the actual payouts through posting 80 and verifies that each loaded reserve can pay in full on the smaller budget. Increasing the larger one leaves those signs unchanged. The native replay checks both priorities and both traversals for every match and both orders of the rival on each new load. The three-grant challenge covers all 54,872 ordered starts. **None match.** The challenge provides no positive transfer evidence.

Run `python3 -IBS read.py` for the enumeration, every matched payment and the work comparison. Run `python3 -IB acquire.py` with the native dependencies to regenerate and check the 36 releases. The comparisons are deterministic on a common opening. They establish a conditional calibration in local counts. A general rest frequency and massive dispersion remain open.
