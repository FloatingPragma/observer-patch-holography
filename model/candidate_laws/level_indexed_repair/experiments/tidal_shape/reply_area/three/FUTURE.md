# Can X predict the next entry in Y’s book?

**2a and 2b · OPH-09 and OW-27.** On the [moved inlet](TRANSFER.md), X needs just one bit per receipt. Did the payment come from position 1? From the last 156 bits, X predicts how many more local receipts precede its next payment to Y and which **216 receipt and issue pairs** Y will write starting with that payment. This tests Community’s proposal on free releases, including overlapping trips.

[Plan](CROWDED.md) · [Native books](busy.json.gz) · [Reader](future.py) · [Acquisition](busy_acquire.py)

On Level 2 X is 38, Y is 33 and position 1 is 37. On bounded Level 202 X is 12, Y is 5 and position 1 is 25. For scoring, X and Y count payments from X to Y and match the same ordinal. They compare their records later. X predicts a count on its own clock and an ordered sequence on Y’s. No elapsed times between the observers are supplied or inferred.

## Why a forecast is possible

On a cleared tree, a separated input at position 1 follows the numbered issues until it leaves. The [enumeration](future.py) visits all 126 circuits of 865 entrances on each placement. Each gives 483 receipt and issue pairs at X, 216 at Y and 161 payments from X to Y. The only way into Y’s side from position 1 is through X. Thus the first such issue on a circuit matches the first such receipt at Y. Count forward cyclically from each X pair to the next X-to-Y issue and read 432 symbols starting at the matching Y receipt.

Across every occurrence of each of 27,048 different 156-bit windows the forecast is single valued. At 155 even the full signed pairs permit different first replies by Y. The rule uses the tested contact chart and separated circuits. Its future answer assumes the record continues in this class long enough to read the target.

## Which overlaps matter?

For each feeder length use a single opening surplus at its last worker. No later grants. Keep X’s issue numbers 156 through 795 inclusive in every run, even if the input is unrecognizable. The following counts apply to each intake priority. The two service traversals give identical books.

| Feeder stations | Level 2 overlaps / entrances at 1 | Bounded 202 overlaps / entrances at 1 | Level 2 overlaps / entrances from 1 to X | Bounded 202 overlaps / entrances from 1 to X |
|---:|---:|---:|---:|---:|
| 4 | 0 / 3,427 | 0 / 3,427 | 0 / 1,355 | 0 / 1,355 |
| 3 | 0 / 3,532 | 4 / 3,533 | 0 / 1,396 | 0 / 1,397 |
| 2 | 650 / 3,523 | 588 / 3,523 | 0 / 1,392 | 0 / 1,393 |
| 1 | 2,870 / 3,456 | 2,871 / 3,456 | 319 / 1,366 | 352 / 1,366 |

The overlap diagnostic checks for surplus already in the downstream tree before the service that brings the next unit. The reader separately tests a condition entirely in the journals. Erase the feeder and position 1. Take the first issue number at each remaining worker and the number of receipts X identifies from 1. Send that many individual payments through X, one after another, with a return to 1 ending each path that reaches it. Compare **all eleven signed books** against these reconstructed paths.

For two to four feeder stations every symbol agrees. These paths belong to the forecast class. The preceding doors inferred from the eleven first issues have no mutual pair. Extend them by letting 1’s preceding issue point to an outlet. With repeated separated entrances at 1, every visit from 1 to X then generates the next such path. Erasing 1 leaves the eleven journals unchanged through those paths. Thus upstream clearance is unnecessary for the reading on these books. The full-book comparison is retrospective.

## Scoring every window

* **Two to four stations.** All 7,680 windows predict both X’s remaining receipt count and Y’s complete word. Scoring the same prediction at the following directed ordinal fails every time.
* **One station.** All four releases fail the eleven-book comparison. All 2,560 X windows break strict receipt and issue alternation. The payer bits alone give 2,516 missing keys, 42 correct predictions and two false predictions. All 44 hits occur on Level 2 at the original intake priority.
* **The two misses.** After X issues 353 and 374, it has already heard 354 and 375 receipts respectively. The predicted additional count is three. X pays Y after zero more receipts. For directed ordinals 118 and 125 even Y’s first issue is wrong. In both cases the forecast word matches the next ordinal instead.

**A retrospective local check.** X can count the receipts already held in excess of issues. Among the 44 one-station dictionary hits this surplus was zero on all 42 successes and one on both errors. Requiring zero would also retain all 7,680 successes on the longer feeders. This test was chosen after inspecting the two misses. [Fresh preparations](START.md) disprove that condition and give a bound for separated trips.

No future was truncated. The windows overlap and the preparations are controlled. Counts are exact on these journals. Neither alternation in a past window alone nor a successful dictionary lookup guarantees the future stays separated. A calibrated optical signal and its physical delay remain open.

Run `python3 -IBS future.py` here. For the native comparison use `python3 -IB busy_acquire.py` in the repository environment.
