# Can A and Y agree on a forecast while X’s journal stays closed?

**2a and 2b · OPH-09 and OW-27.** Yes on these preparations. A keeps its own first issue and each intake through its 53rd return from X. Two other observers each report one early door number. Together these readings decide whether the trips remain separate on the tested interval. For separated trips they also locate Y’s first predicted receipt. The procedure uses no supplied initial X door and no elapsed-time conversion.

[Fixed questions](TWO_BITS.md) · [New releases](held.json.gz) · [Acquisition](held.py) · [All-compatible check](clearance.py) · [Prediction from 52 intervals](SAFE.md)

## The questions and the test

Use a resident at each station and 24,000 extra at 13 on the same two-station feeder as [the earlier releases](../balance.json.gz). No further grants. On Level 2 A, X, Y and position 10 are observers 37, 38, 33 and 64. On bounded 202 they are 25, 12, 5 and 16. A groups consecutive incoming payments before closing the intake. Each group comes from X, the feeder at 12 or both. A’s own first issue and those groups fix all its intervening payments. There is no assumption of communication before Y makes its readings.

1. Did position 10 first pay through door 0? Use that bit with A’s book to check for overlap.
2. At Y, was the first payment after receiving from X for the third time through door 2? On separated trips, use this second bit to locate the first predicted crossing at Y.

| Decision | Earlier 68 | New 64 | New 64 with both door numbers |
|---|---:|---:|---:|
| Separate and aligned | 64 | 46 | 48 |
| Overlap established | 4 | 12 | 16 |
| Separation undecided | 0 | 4 | 0 |
| Separate, crossing undecided | 0 | 2 | 0 |

We chose both bits on seeds 1477–1493 and [fixed the questions](TWO_BITS.md) before running seeds 1494–1509. **The prediction of complete coverage failed.** On bounded 202 seeds 1495 and 1502 the first bit merges doors 1 and 2 at position 10. Both overlap answers survive. On Level 2 seed 1506 the second bit merges doors 0 and 1 at Y. Two crossing dates survive. This happens on both intake priorities. Keeping both three-valued answers is a repair to the reader after inspection. All 132 releases are covered on that test. A future opening can still be ambiguous.

## How a prediction earns its date

Keep A’s first door fixed and try all three first X doors and all 59,049 lists of first doors at positions 2 through 11, including mutually pointing pairs. Branch only when an unknown first door is needed. At each of its first 8,000 services station 13 pays each door once. Position 12 first pays A within three such payments and its next door is then known. Before that payment the other workers are quiet. The longest retained continuation uses 5,963 further pairs of lane services. This bounds the supply. Neither these services nor the first payment to A provide a physical clock.

Keep **all** continuations matching A’s receipt groups through return 53. Both additional reports have been issued by then on every surviving continuation. At each A payment to X count earlier launches less payments back to A and downstream exits. This equals the outstanding downstream stock by conservation. Zero at every launch gives separate trips. Check through the 216th Y pair from the last target crossing. The service calculation allows overlapping trips throughout. No match to a predicted word is used to select a continuation.

The [separated-trip implication](SAFE.md) applies once this premise holds. At each return number $n$ from 53 through 265, A’s preceding 52 payment counts predict 216 consecutive payer and issue pairs at Y. The first payment to Y after the corresponding X payment to A reaches Y on its $n$th receipt from X or its next one, according to which payee came first in X’s opening turn. Accept a date only when all retained openings agree on this order. X’s first door and the scored Y words are disclosed for checking.

Every admitted word matches. There are 13,632 checks on the earlier releases and 9,798 on the new ones under the fixed questions. The three-valued comparison raises the new count to 10,224. These are overlapping windows with repeated priorities, not independent trials. Each prediction uses A’s counts up to the return in question. No forecast requires a universal time origin.

## Why serial replay and physical separation differ

On bounded 202 seed 1508 both priorities give one previous unit still outstanding at launches **143, 485, 827 and 1169**. Yet the [eleven signed books](../future.py) match a replay that finishes each trip before the next, and all 213 predictions per priority match on disclosing X’s starting door. Serial replay suffices for the word. Inferring clearance requires the additional comparisons. Both readers above reject this release for overlap before looking up the word.

For an independent control on the earlier samples, supply X’s first door as in the previous experiment. Without either extra answer, three bounded 202 cases still permit both possibilities at return 53. The last shared returns of competing continuations are 89, 54 and 123 on seeds 1482, 1485 and 1487. By return 124 A’s book suffices on those earlier samples. This last control keeps the supplied X door.

Run `python3 -IBS clearance.py` to replay the comparison. Run `python3 -IB held.py` with the repository environment to reproduce all new signed books under both service traversals.
