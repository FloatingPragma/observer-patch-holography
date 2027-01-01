# Predicting Y’s book while X keeps its own closed

**2a and 2b · Moved feeder on Level 2 and bounded Level 202.** Two neighbours of X can compare records without reading X’s journal. A dates each receipt from X by counting **all** of A’s receipts. The gaps are 3, 6 or 9. Given 52 successive gaps, A can predict both Y’s full comparison table and 216 consecutive payer and issue pairs at Y. The [reader](check.py) gets every entry right on [four long releases](../moved.json.gz) and [56 phase controls](../phase.json.gz).

| Placement | A at position 1 | X at position 0 | Y at position 3 | A’s receipt range on the long release | Y’s first tested receipt |
|---|---:|---:|---:|---:|---:|
| Level 2 | 37 | 38 | 33 | 958–1,294 | 271 |
| Bounded 202 | 25 | 12 | 5 | 963–1,293 | 273 |

## What A predicts

A keeps its 151st through 203rd receipts **from X**, subtracts adjacent dates and looks up the 52 gaps. The comparison table counts the last issue doors of Y and its three neighbours over one circuit of 865 separated entrances at A. The [parent experiment](../TRANSFER.md) uses this table for the conditional entropy. The second prediction starts with the first X to Y issue following the last X to A issue in the sample, in X’s issue order.

For the second test the preparation supplies X’s initial door. Its three successive payees in position numbers are 2, A, Y on Level 2 and 2, Y, A on bounded 202. Thus Y checks from the 203rd or 204th receipt from X respectively. Shifting the starting ordinal one earlier fails on all 60 records. For example, on both long releases the first three payers are X, X and position 6, with Y issuing on doors 1, 2 and 0. There is no assumption that A can deliver a forecast to Y before those events.

## How many readings?

On each placement the reader partitions all 108,990 admissible last-door configurations into 126 circuits, generating both observers’ books by following single payments. It tests every rotation of the 161 A marks. The 9,016 distinct 52-gap words each fix one answer including the ordered Y block. **51 gaps can leave two different tables.** If Y also supplies its own cyclic word of 216 pairs, ignoring its starting point, 48 gaps suffice for the table and 47 can fail. The archive test uses A’s first 48 sampled gaps and Y’s own pairs 151–366. The full signed books and entrance registration enter separately to check the predictions.

Y’s cyclic word alone leaves fourteen possible tables in each of four classes. For every fixed separation from 1 to 161 marks, replacing A’s ordered gaps with one total interval leaves at least one case with all fourteen possibilities. A raw X clock report at each X to Y crossing also has a limitation. In separated trips X receives once per issue and pays Y every third issue. All successive X dates therefore differ by three. A varying date origin is no measurement of these gaps at A.

These comparisons use the supplied contact chart, the specified population of closed circuits and later disclosure. A and Y occupy the same lane. No direct A to Y service, registration of A’s clock in Y’s book, physical time per gap or sampling weight for a circuit is assumed. The repeated priority and traversal checks are dependent.

Run `python3 -IBS check.py` here. [Cases](cases.json) contains the two long examples and explicit short-window collisions. A Y pair is encoded by three times the payer position plus the issue door. A cell lists doors in position order 3, 6, 8, 0. The two counts differ despite identical available inputs. For the shorter control the rhythm is Y’s least cyclic rotation.

## When two trips overlap

Can A still date Y’s word if another unit can arrive at A during a trip? Use the [same 16 crowded releases](../FUTURE.md) and [fixed windows](BUSY_PLAN.md). Take every 52-gap window ending at A’s 53rd through 265th receipts from X. Keep the dictionary, target and crossing rule above. Test a second reading from A’s own journal at the same marks. Count payments **from A to X** between successive returns from X, multiplying each count by three.

Why three? On a separated trip a return from X is caused by one payment from A to X. Until that return A has no intervening issue. A pays X every third issue and issues once per receipt. So the original receipt gap equals three times the difference between the ordinals of the two initiating payments. When activity overlaps at A, its receipt count can change. If trips beyond A still proceed separately, the issuing ordinals still identify the same trips. The [reader](busy.py) verifies the ordinals against X after making the forecast and checks that the eleven downstream books replay as separated trips at feeder lengths 2–4.

| Feeder length | Correct from receipt gaps | Correct from directed counts | Wrong from directed counts |
|---|---:|---:|---:|
| 4 | 852 | 852 | 0 |
| 3 | 748 | 852 | 0 |
| 2 | 0 | 852 | 0 |
| 1 | 0 | 0 | 100 |

Each row has 852 overlapping windows, combining both levels and intake priorities. All remaining windows lack a dictionary entry. Every prediction from receipt gaps that could be made was correct. All 2,556 successful directed predictions give Y’s full 432 symbols, and none match at the following crossing.

**The shortest feeder breaks the comparison.** On Level 2 the directed count gives no key. On bounded 202 the two priorities give 50 keys each, all wrong. The first miss ends with A’s 61st receipt from X. Y hears X for the 62nd time, then issues through door 1 where A predicts door 0. Here overlap reaches X. A dictionary hit alone cannot certify separation. This transfer test establishes neither a table of last choices at overlapping entrances nor an elapsed duration.

Run `python3 -IBS busy.py` against [the signed releases](../busy.json.gz). The checks use [the eleven-book comparison](../future.py) only after scoring.
