# H can date an anonymous record and predict P's work

**2a and 2b · Level-indexed repair v0.1 · two bounded Level 202 placements.** At each turn H remembers just whether it received an odd number of payments since the preceding turn. Given **38 consecutive bits**, H can identify the preparation, placement, funding at P and start of the reading on the finite family below. With **52 bits** this remains true with one wrong answer and one flagged erasure. Both lengths are minimal for these guarantees. The same identification predicts how many fresh units P needs to buy 360 issues and which outgoing door at P pays H.

[Predictions by stage](PLAN.md) · [Executable releases](acquire.py) · [First archive](answers.json.gz) · [Priced copies](priced.json.gz) · [Independent replay](read.py)

## What the two observers count

Keep the [eight preparations on each placement](../mixer/README.md). Call the placements A and B in that order. P counts receipts from H to 28, then receives a laboratory grant. H counts its own successive triples of outgoing issues. Its group j contains the receipts before triple j and after the preceding triple, or from the opening for group 1. An empty intake is even. No duration per group is assigned.

The decoder knows the possible preparations and acquisition protocol. The only input on a test copy is one contiguous parity word. The two possible grants are +2 and +9. For +2 the first group is 29+r, and for +9 it is 37+r, where r can be any integer from 0 through 7. These paired ranges are supplied. An arbitrary unknown start is outside the result.

## Why the other payers matter

Keeping **only** payments from P leaves every +2 stream starting at 29 identical for 60 groups with its +9 counterpart starting at 37. The extra seven units pay for an extra active turn of eight groups. H also receives payments through its other two doors. The parity of those receipts differs at the two dates. Counting all payments modulo two combines these readings in one bit.

For each placement and preparation the old +21 record supplies eight differences in P's job bill and one named receipt at D. Those fix the two responses at the end of 28 in the [branch calculation](../mixer/read.py). Starting with five available units above reserve predicts the P stream at +2. Shift that prediction by eight for +9. For both, take the parity of the other two payers at the corresponding dates from just the earlier FS +21 record at that placement. Combine it with P by exclusive or.

The anonymous test was chosen after seeing the +2 runs, before the +9 releases. **All 960 new +9 answers** on groups 37–96 agreed with the forecasts, both for the parity and for the P stream separately. Repeating the +2 runs with a diagnostic purchase left every original journal unchanged. The 256 windows overlap on 32 releases.

## Proof of the reading and its error budget

There are 2 placements × 8 preparations × 2 grants × 8 starts. Form one predicted word for each and truncate to a common length. The [reader](read.py) checks all 32,640 unordered pairs, then reads the actual windows and verifies the corresponding entries.

| Length | Minimum number of differing bits |
|---:|---:|
| 37 | 0 |
| 38 | 1 |
| 51 | 3 |
| 52 | 4 |

At positive distance an exact observation has a unique source in the list. Deleting one known position reduces every distance by at most one. With remaining distance three, at most one word lies within one flipped bit. At distance three before deletion, erase a differing position and split the two remaining differences between the alternatives. Both can give the same record. Shortening cannot increase minimum distance. This proves both minima. An unflagged skipped turn changes the alignment and has no such guarantee.

## Two other predictions from the same answer

**P's bill.** A disposable copy at the moment of the grant receives no returns while P buys 360 issues. The original bill at 28 was 357. With the grant g, P has 3+g units above reserve. Each remaining issue needs one fresh unit, so the prediction is 357−g. All 32 direct purchases cost **355 or 348**, including the expected request patterns and delivery records. A silent delay need not change this price.

**Which door at P leads to H?** A check designed after acquisition uses the two port-resolved journals, without looking up a neighbour in the chart. After recovering the date, count from the opening. Test each incoming code at P as a delimiter. Count issues on each P door between the previous and current delimiter, starting at the opening. Compare with each H receipt code in the corresponding groups. Discard delimiters with too few receipts. Score by the sum of absolute count differences. The placement inferred from the parity predicts the following unique matches.

| Placement | P delimiter | P issue | H receipt | Score | Least competing score over the 52-bit windows |
|---|---:|---:|---:|---:|---:|
| A, H 662999 | 4 | 1 | 4 | 0 | 13 |
| B, H 1728345 | 5 | 2 | 4 | 0 | 12 |

Codes 0–2 are issues and 3–5 receipts. The least competing scores on the full 60 groups are 15 and 14. The unique matches agree with the supplied chart. This determines a correspondence of the two books under the tested same-group rule. The check needs the full records separately. It does not determine the reverse outgoing door at H, a distance, a metric or a field equation.

## The earlier one-unit test

With the origin and P's payment registered at H, count presence on groups 29–88. At zero grant A-YX equals B-FS and A-WX equals B-VS. Those are the only two collisions. At +1, H reads no on the A members and yes on the B members at group 31. At +2 a different collision appears, A-YX with B-VS. More funding alone does not order the information in this reading.

At +1 the sixteen histories first separate by group 67. B-YS and B-WS coincide through 66. Read groups 31, 34, 37, 39, 42, 52, 55, 62, 65 and 67. These ten answers identify all sixteen histories. The decoder then predicts all 336 answers at 68–88 and all 960 on the +2 copies. The F and Y +1 runs were previously known. Eight +1 and all sixteen +2 releases were added at this stage.

Ten fixed questions are necessary through 67. For every pair list the positions where their readings differ. A sufficient set of questions must intersect each list. Choose one remaining list and try each of its positions. Delete every list containing that position and charge one plus the minimum for the rest, with zero cost when no lists remain. Taking the minimum exhausts every possible fixed set by induction. The replay returns ten. If questions may depend on earlier answers the worst case is **six**. Minimize over the first informative question, charging one plus the larger of the two remaining costs on later positions. A singleton costs zero and an impossible split costs infinity. The reader checks this second recurrence too.

## Replay

Run `python3 -IBS read.py` with Python 3.10 or later. It checks both digests and replays 782,536 credits across 56 recorded releases, including the 16 repeated +2 copies. With the reference dependencies, run `python3 -IBu acquire.py` then `python3 -IBu acquire.py --priced` to reproduce the files in both service orders. The optional purchase is taken on a fork. No native repair rule was changed.
