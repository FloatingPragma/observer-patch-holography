# When must worker 9 keep its last unit?

**1 and 2a · OW-04 · Level 0, placement 1.** Give one unit to worker 1 on opening 5007 with reversed priority. After 16 transfers the next payer is 1 again. Worker 9 has counted 94 receipts and has door 1 ready. If 9 spends its last unit, it will pay 24 while 1 is also paying. **9 must stay quiet.** The comparison uses signed records on other openings and no measurement of a quiet visit.

[Reader](books.py) · [Preparations, assumptions and controls](README.md) · [Related result for larger memories on one opening](../quiet_doors/SIGNED.md)

## What the observers keep

Erase the first lane and every visit length from the [55 calibration runs](calibration.json.gz). Keep the announced grants, the complete signed local books before and after the grants, the contact chart and the incoming priority. Keep just the opening books at 5007. Use the same retrospective selection as before. No single-release test book enters this inference.

Assume alternating lanes, ordered delivery of each issue within that service, rotating doors, unit accounting and a complete run through two consecutive empty services. All grants enter together before service. There are no pending permissions. On the full mask a worker's count can depend on its identity, balance, next door, last two signed contacts and last two incoming slots at fixed priority. Every count from zero up to the balance capped at three is allowed. Use one deterministic response per input across runs. In particular, a silent visit changes no input. An unseen counter of idle visits or a record of the origin of funds could change the conclusion.

## How the books force a quiet visit

Match the successive debits on each directed working door to the corresponding receipts in order. These two entries have the same service rank. Rank names an opportunity to send in the alternating schedule. Each observer counts its own receipts. The ranks supply **no elapsed times**.

Set rank zero at the first visit to the funded lane. All workers whose first new entry is a debit received a grant. An earlier visit to the opposite lane must therefore have been silent. A worker whose next entry is a debit must pay at its first opportunity. Waiting through an unchanged input would repeat the zero response until the book changed. A new receipt would contradict that next entry. Hence a lone debit between two receipts, or at a boundary with no adjacent debit, certifies exactly one issue at the input before it.

For adjacent entries at one worker the following bounds hold in every compatible division into visits.

| First and next entry | Difference of ranks |
|---|---|
| Receipt then debit | Exactly 1 |
| Debit then receipt | At least 1 |
| Debit then debit | 0 or 2. Four consecutive debits span at least 2. |
| Receipt then receipt | At least 0 in increasing slot order, at least 2 otherwise |

**One more implication.** If the input between successive receipts is already known to pay, both receipts must share a service. A split would give that worker a sending opportunity and put a debit between the receipts.

Represent each lower bound by an arrow with its signed weight, with a reverse arrow for an upper bound. Adding along any path proves the corresponding bound between its ends. The reader computes lower bounds from rank zero and searches paths of arrows on which these bounds increase by exactly the arrow weight. A difference of two lower bounds by itself would be insufficient. A path from a debit to the next receipt of weight at least three certifies a silent opportunity two ranks after the debit. Initial gaps can also force silence. The final two empty services certify the final inputs. This procedure needs only sufficient witnesses and leaves other divisions undecided.

## The comparison that matters at 9

Use reversed priority on 5415 with all even workers funded. Number each worker's new entries starting at 1. At 9 the tenth entry is a debit to 4. The next entry is a receipt from 24. In between, 9 has one unit at receipt 95. Its last two incoming payments came from 4. The local inputs match the proposed decision on 5007 at receipt 94.

At 1 the receipts at entries 13 and 14 must be together. Splitting them exposes the input that pays at entry 19 on 5123. At 9, entries 11 and 12 must likewise be together by entry 33 on 5098. Both comparison debits are flanked by receipts. The following path, written as (worker, entry), uses those two equalities. At each step switch freely between the ends of the same payment.

```text
(9,10) → (4,13) → (1,13) → (10,12) → (19,10) → (19,11) → (19,12)
       → (16,11) → (27,8) → (27,9) → (24,8) → (9,12) → (9,11)
weights   1, 0, −1, 0, 1, 1, 1, 1, 1, −1, −1, 0
```

The sum is three. This forces the intervening opportunity at 9. Dropping the intermediate payment test admits a gap of one in the weaker system of inequalities. That control checks the inference method only. It gives no alternative law reproducing all the books.

## Coverage and replay

| Priority | Certified inputs paying once | Certified quiet inputs | Needed paying once | Needed quiet | Missing |
|---|---:|---:|---:|---:|---:|
| Ordinary | 1,053 | 992 | 260 | 245 | 0 |
| Reversed | 1,065 | 1,026 | 262 | 245 | 0 |

Apply the [single-transfer induction](README.md#what-is-measured-and-what-is-supplied) for either starting lane. The tables force all 38 single paths per priority, through collection. The forecast includes predicted visit lengths for both possible first lanes. It reproduces the [earlier forecast](read.py) byte for byte. In a separate check the two controls at worker 19 also have one debit between receipts on the signed books. This removes the additional visit measurements on this domain. It leaves the local memory restriction, the service rule and the interpretation of the transferable work as physical matter to be assessed separately.

Run `python3 -IBS books.py` here. To make the predictions with only three scripts and the stripped export in a fresh directory, run

```sh
set -eu
work=$(mktemp -d)
mkdir -p "$work/two_receipts" "$work/charge/junctions/return_probe/held"
python3 -IBS books.py --export "$work/input.json"
cp books.py read.py "$work/two_receipts"
cp ../charge/junctions/return_probe/held/predict.py "$work/charge/junctions/return_probe/held"
(cd "$work" && python3 -IBS two_receipts/books.py --predict input.json)
```

The input has 870,172 bytes and SHA-256 `39090d866072e637f0b35cbd7f46ae8dffe211f0790c0c8125b077685d17f015`. The forecast has 1,613,567 bytes and SHA-256 `80904663826315bd6417ea248d8a73344c363e99ff76e78ca5caba91f9325533`. Run `python3 -IBS read.py` back in the original directory to compare that forecast with all 76 native replays.
