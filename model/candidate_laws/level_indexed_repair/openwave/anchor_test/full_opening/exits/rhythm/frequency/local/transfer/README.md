# Can two observers certify a pulse and its price without knowing the source?

**2a and 2b · OW-02/03/30.** On the four reference preparations they can. Changing the source can fool both readers at once. A stronger test follows the [same pulse while changing only the funding](BALANCE.md). Even the blank and both single prices then fail to fix the pair price. Three extra destination checks restore a conditional prediction in that family.

[Original detector](../README.md) · [Forecast](PLAN.md) · [Native data](books.json.gz) · [Acquisition](acquire.py) · [Independent replay](read.py) · [Three-grant test](triples.py)

## First test

Clear the preparation before launch. Use the [published six-receipt lookup](../start.py) on complete Level 0 with 300 units at each reserve and two grants at 32 on its 54th receipt. A full reading at 32 requires the same bits and successive cyclic positions across all 24 windows. For confirmation 25 must agree at each of its twelve payments among the final receipts of these windows. Neither observer gets the source identities or readings at 18. At 18 test both the wait after the matched path and every overlapping twelve-issue pulse count in the following 24 issues. After clearance and restoration price the job at 13 and 16 independently. The predicted price is two less the number of bits set.

The [first forecast](PLAN.md) covered blank, all 38 singles and all 741 unordered pairs on opening 1744. Of those 780 preparations, 32 returned a reading on 13. The other 767 gave no readable window. Ten of the thirteen had all confirmations from 25. In the [earlier two-listener survey](../../../../TWO.md), 15 pairs at 15 distinct openings gave the same four main prices. The six cases on 1744 were already counted. Across the 84 further comparisons on the other fourteen openings the table recognized no window. This is a narrow detector.

| Starts on 1744 with both readers agreeing | Number | Timing correct throughout | Price correct |
|---|---:|---:|---:|
| Blank, 34, 37, (34,37) | 4 | 4 | 4 |
| 35 | 1 | 1 | 1 |
| (9,28) | 1 | 1 | 0 |
| (23,35), (23,37) | 2 | 0 | 2 |
| (33,35), (33,37) | 2 | 0 | 0 |

On individual windows 120 of the 312 answers at 32 got both measurements right. Of the 120 comparisons with 25 agreeing, 60 got both right. These windows overlap. Seven of the ten sustained agreements predict pulses. Only the original three positive preparations among those seven pass both tests.

**Example.** On (23,37) and (33,37) both readers call the pair. After the reference path reaches 18 at 275 outgoing payments the next pulses in both cases are at 277, 284, 289 and 296. The expected gaps of six alternate between seven and five. The first preparation saves two and the second saves one. Distinguishing the pulse trains from the original still leaves these two prices unresolved. This setting includes the intervention at 32. The [separate fixed-probe exclusion](../../../work_scale/README.md) has no such intervention.

## Can the route through 34 correct the error?

On (23,37) the first payment by 34 after the matched arrival from 29 goes to collection. On the original pair it pays back to 29. That suggested the [second forecast](TRIPLES.md). It moves one pulse train one issue later depending on 34’s payment. It also uses [three paths](../../../../lattice/spatial_reading/README.md) to decide which reading to count toward work. The forecast scores the 24 issues following the reference arrival. Some pulses are already visible when the longer routes arrive. This checks the joint records and makes no advance-message claim.

All **9,880** sorted triples were checked, including repetitions. A filter requiring six single intakes per window and a valid lookup on each left 129 possibilities. Only 34 had sustained agreement. Each of those had exactly four route comparisons.

| Accepted triples | Number | Actual pulses | Dates as originally predicted | Dates after correction | Right price before / after |
|---|---:|---:|---:|---:|---:|
| All confirmations | 34 | 25 | 15 | 11 | 3 / 3 |
| Predicted signal present | 6 | 6 | 6 | 2 | 0 / 0 |
| Both displacements match | 9 | 9 | 3 | 1 | 0 / 0 |

The last two rows are overlapping subsets. All six positive readings required more than two extra bids. The corrected rule fails, even when both route displacements agree. The third forecast clause in particular has nine tests and no correct price.

## How to check

Use `python3 -IBS read.py` and `python3 -IBS triples.py`. The first enumerates 864 distinct preparations in both priorities, reading the signed books, delivered maxima and direct reports. A report of 11 before launch is at most zero relative to its launch credit. The projection floors earlier reports at zero and uses only strictly positive relative credits for the first sample of each tested window. The native check compares these same floored marks. The first acquisition used the settlement origin for 18 on three preparations that already paid at 18 before launch. The replay exposed that error. The published archive was reacquired from the launch origin.

The second checker rejects triples that cannot pass on the whole-intake counts and maxima alone. Full intakes commute for these readings and a permutation of simultaneous receipts preserves the signs read at 25. It repeats the detailed test with reversed priority on every confirmed triple. With native dependencies, `python3 -IB acquire.py` checks the 13 readable starts at 1744 and the four main controls at 519 for both priorities and traversals. It compares the complete payments through release, restoration and probe. The triples are a finite calculation on the same service.
