# Can 23 tell 8 what happens after a single release?

**2a and 2b · OW-03 calibration · bounded Level 202, opening 1486.** Give 10 and 3 forty units each. Choose one release with no further input or forty separate admissions of one pair each, clearing after each. No one tells 23 or 8 which program ran. Neither receives grants. **23 can predict a later payer gap at 8** from its own first few receipts on this menu.

* At 23 start on the first receipt from 40. Count subsequent receipts up to and including the next from 38.
* At 8 start on the third receipt from 19. Count subsequent receipts up to and including the next from 21.

| Program | 23's earlier gap | 8's later gap |
|---|---:|---:|
| Forty separate pairs | 3 | 1 |
| One release | 5 | 3 |
| Twenty separate pairs, then twenty together | 3 | 3 |
| Twenty together, then twenty separate pairs | 5 | 1 |

Use the [two cleared preparations](PAYMENTS.md#what-was-measured), shift and route zero, commands 0 and 1, thresholds 113 and 118, each intake priority. The last two lines are controls. An unannounced later choice defeats the forecast. In particular, the separate-pair program and the third program share the **entire** past through twenty admissions. This is a retrospective comparison. The two-program gap rule was deduced independently of the new release books, then checked against them.

The order in the table is causal. Starting after the ending receipt at 23, take the first payment to 38, then the first onward to 21 and similarly to 8. Match both ends by directed ordinal. The chain arrives at contact 11, 25 or 26 at 8, before the third payment received from 19 at contact 45 or 46. A contact counts either sign. This demonstrates order, without presuming that the payload transmitted a forecast. No lane number serves as a date.

## What became of the clock at 10?

Take command 0. On every issue at 10 mark a hit if the current door is 1 and the immediately preceding **contact** was an issue through door 0. Start afresh at clearance. Door 0 pays 23 and door 1 pays collector 42. No grant mark enters this question.

On the forty separate pairs this gives **6 and 45**, the very issues selected by the earlier first-after-grant question. On the single release it gives **3, 6, 9, …, 75** on the same 78-issue clock. On command 1 the single release gives no such pair. This excludes a drive-independent period of 39 for this reader. It does not test all possible excitations. The [minimum intervention proof](ANYTIME.md) also permits arbitrary independent grants between services. There the same complete eight words for the first 39 issues of preparation 0 require at least **15** funding cuts, yet allow **zero through ten** hits under the old grant-dependent question.

## How much can a partial record certify?

Here restrict the programs to equal positive integer batches at 10 and 3, with clearance between batches. Use as target the separate-pair books. Omit grant marks and batch boundaries. An observer's word contains all issue doors and incoming slots in order. The six unfunded observers are 19, 8, 21, 38, 23, 40.

For preparation 0 the entries give the minimum number of batches and the total number of compatible programs. Both priorities give the same table.

| Evidence | Minimum for 20 pairs | Programs for 20 | Minimum for 40 pairs | Programs for 40 |
|---|---:|---:|---:|---:|
| Nothing beyond totals | 1 | 524,288 | 1 | 549,755,813,888 |
| Only the 01 hit sequence at 10 | 3 | 598 | 5 | 537,004 |
| 23 alone | 4 | 122,880 | 8 | 15,099,494,400 |
| All six unfunded observers | 5 | 67,584 | 10 | 4,567,597,056 |
| 10 alone | 13 | 128 | 26 | 16,384 |
| 3 alone | 17 | 8 | 34 | 64 |
| All eight words | 19 | 2 | 38 | 4 |

Batches (2, 1, 17) and (2, 1, 19, 1, 17) attain the two hit-only minima. For the full words one can combine admissions 3 and 4 in either twenty on preparation 0. On preparation 1 the same full-word counts hold, merging 4 and 5 instead. Thus hiding the program leaves some ambiguity even for the whole group. Keeping the admission records resolves it.

## Why the enumeration is exhaustive

A batch adds its size at each funded site using [the continuation interface](../../continuation.py). Pay under [the ordinary cap of three](../../SPEC.md#opening-and-service). At clearance every worker still has one. The [door theorem](../phase_marks/DOORS.md#predicting-the-eight-answers-from-the-source-distribution) fixes the upcoming doors given the initial report and total granted, irrespective of batching. For every twenty pairs returning to those doors, local issue counts in order (19, 8, 21, 38, 23, 10, 3, 40) are (6, 18, 9, 9, 18, 39, 39, 6). To see uniqueness, the difference of two candidate count lists is a multiple of three at each site. The difference in turns obeys three times its value equal to the sum on neighbouring doors, taking collector value zero. A maximum or minimum propagates to collection. The counts in the table satisfy the balances directly. Each twenty pairs translate the door sums by zero. In particular a single forty-pair release gives twice these counts.

For ordered words retain also the next service lane. These data suffice at clearance because priorities are fixed and old pages, settlement times and masks never enter the decision to pay. At every reachable pair of total d and lane, record every possible batch from 1 to 40−d, the next lane and all eight new words. The [native acquisition](gather.py) tests both traversal orders on the original books. It records 956 transitions for preparation 0 and 992 for preparation 1 per priority in the [archive](bursts.json.gz). They are reused transitions, not independent statistical trials. The acquisition also replays the minimum unrestricted schedules for the two recorded starting lanes in [the other comparison](ANYTIME.md).

The [reader](bursts.py) computes every transition separately under the service rule, checks serial counts and reproduces the original forty single-pair books. Starting with the empty prefix, extend each matching path by every batch. Discard mismatches with the required next bytes. Merge counts with the same total, lane, consumed lengths, number of batches and, for the 01 test, previous contact at 10. Each batch increases the total. At the specified total require the full target. Reading nothing gives exactly $2^{m-1}$ ordered compositions of m, an independent check. The mass, elapsed-time scale and free material phase remain open.

Run **python3 -IBS bursts.py** and **python3 -IBS anytime.py** here. Native verification uses **python3 -IB gather.py** in the reference environment.
