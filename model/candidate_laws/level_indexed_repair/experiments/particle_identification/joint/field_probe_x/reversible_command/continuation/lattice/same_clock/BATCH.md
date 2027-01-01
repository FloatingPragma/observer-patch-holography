# Two successive receipts distinguish proposed clocks

**2a and 2b · Bounded Level 202, mounted optical experiment.** Observer N (33358336) received two payments in succession. The usual detector still gave every one of its previous answers. Its neighbour W (32670721) kept exactly the same book. Three payments to W now test whether a proposed reading of elapsed time at N can also explain the observations previously used to calibrate Y and Z in a separate experiment.

**The proposed clock fails this comparison if W can read a ratio of durations from its own book.** This permits W to use its entire history, with a fresh origin and scale in each trial. A clock that uses additional messages, or a variable wait missing from that book, can evade the test.

**Registration matters.** These runs designate readers 0 and 7. W sees its payment codes. In a [new registration](peer/README.md) N and W also receive one another’s clock marks. W then distinguishes the orders and the identical-record premise above no longer applies.

## What changed in N’s book

Use the [optical preparation](../README.md) and its ordered grants. Originally each grant cleared before the next. Move one P grant forward within the same WP command. With Z ready to pay N, supply P before that payment. Z and P pay N in recorded priority order. N pays W then P. W and P pay their buyers. This is a controlled batch on the mounted instrument, with the same list of grants, including the recorded resets. The controller replays that list. It no longer needs to detect the clearance of the two separate grants.

On the 144-command tour, interval 69, the local order changes from

    receipt 962, issue 2517, receipt 963, issue 2518

to

    receipt 962, receipt 963, issue 2517, issue 2518.

On the 2,305-command tour, interval 129 has the same change at receipt 1802 and issue 4677. In the repeated test use intervals 129, 340, 593, 806, 1033, 1243, 1369, 1402, 1404, 1442, 1444 and 1454. Each swap is after the seventh receipt and before the fourteenth. The intervals and all detector answers decoded at N are unchanged. This preserves the measured correlations **49/256 and 1/256** after 28 receipts. Counting the correlations gives no way to choose a duration for a consecutive receipt.

We ran all three variations on both mounts. Only the indicated adjacent entries of N’s book differ. The other nine local books, including W’s, agree byte for byte with their own original runs. The readings we use are the signed payments in the books. The order of unrelated operations in the replay carries no time information.

## A short test of 106 against 112

Use the [clock tested on Y and Z](../../../../../../../collective_current/phase_transport/paired_clock/period_bounds/dispatch/MEMORY.md). Price an issue at one unit. A run of one to seven issues and the receipt that ends it together cost p > 7. A receipt immediately following another costs t > 0. An ordinary interval at N costs 14p. Our changed interval costs 13p+t. For p=8 this gives 106 at t=2 and 112 at t=8.

The following rows give four recorded events in strict order. N issues to W, W receives and pays back, N receives. In each row the first event is the seventh issue since N’s previous receipt. W’s receipt thus lies strictly within **p−7** of N’s indicated return. The [reader](returns.py) matches both contacts and checks both local orders on each affected tour.

| Tour | N issue | W receipt | W issue | N return |
|---|---:|---:|---:|---:|
| Short | 1929 | 644 | 880 | 737 |
| Short | 2559 | 854 | 1165 | 979 |
| Long | 3513 | 1172 | 1672 | 1353 |
| Long | 53346 | 17783 | 24052 | 20474 |
| Long | 83325 | 27776 | 37240 | 32069 |

At the **same conversion** in both trials, W’s span from 644 to 854 has to lie within p−7 of 242p originally and of 241p+t after the swap. At (8,2) the open intervals are (1935,1937) and (1929,1931). No fixed reading fits. At (8,8) they coincide. This first test needs a stable scale.

## Allow W to change its scale

Take the two consecutive spans delimited by W’s three long-tour receipts in the table. Require only that W assigns the same **ratio** r of first duration to second when given its identical complete book. Within each trial these durations must admit a common comparison with N that respects strict payment order. The conversion can change by any positive constant between trials.

The two differences in N return counts are D=19,121 and F=11,595. The error in each span is less than p−7 because both receipts lie to the same side of their enclosing return. Divide by p, bounding this error by one. All twelve consecutive receipts fall in the first span. Thus

    original        r > (D−1)/(F+1)
    twelve changes  r < (D−12(1−t/p)+1)/(F−1).

For both to hold requires

    12(1−t/p)(F+1) < 2(D+F)
    t/p > 1 − (D+F)/(6(F+1)) = 9715/17394 ≈ 0.55853.

When both trials use the same p, retain the actual width ε = 1−7/p in place of one. The bound becomes 1−(D+F)ε / (6(F+ε)). At p=8 it requires **t/p > 262925/278283**, about 0.945. These are necessary conditions. Satisfying one need not give a consistent clock.

The [separate Y and Z comparisons](../../../../../../../collective_current/phase_transport/paired_clock/period_bounds/dispatch/MEMORY.md#where-the-free-comparison-adds-information) require t < (p−2)/2, hence t/p < 1/2, under the proposed common price rule. The two requirements cannot be met. Even distinct p in the original and changed optical trials would leave the ratio bound on the changed one intact.

**Control.** At p=t=8 the measured optical comparisons admit a common assignment of dates to the exterior books. For each leaf, bound each incoming receipt below by the later of the two N issue dates. Bound each return issue above by the earlier of the two N receipt dates. Every upper bound exceeds all preceding lower bounds on that leaf. Strictly increasing dates can therefore be interpolated on each finite book. Passive buyers have no returns and can be dated afterwards. This is a consistency witness for the optical contacts alone. It requires no uniform W rate and provides no independent duration standard.

## Why W cannot just copy N’s rule

Even before changing the order, three signed payments in short interval 69 impose these enclosures, with R for receipt and I for issue.

    W R836 < I1138 → N R958 < R959 < I2508 → W R837
    N R959 < I2508 → W R837 < R838 < R839 < I1141 → N R961

One W period strictly encloses one N period. Two N periods strictly enclose two W periods. Every period shown contains an issue. Giving each reader its own constant ordinary period already fails. This motivates allowing W a nonuniform clock in the ratio test.

## Scope and replay

A different record at N is available for later comparison. W could revise its assignment after learning it. If waiting changes while W’s own book stays fixed, elapsed time can also remain underdetermined. The exclusion concerns a deterministic W-only reading with a constant conversion per trial. It does not preclude a shared reconstruction from richer records.

Run `python3 -IBS batch.py` to replay the [short](records.json.gz) and [long](later.json.gz) books and the [edits](batch.py). The exact changed records are stored as the original tickets plus the listed six-payment reorderings. The long tickets are reconstructed and checked against their digest. With the native dependencies, `python3 -IB batch.py --native` repeats all six runs and checks every resulting book, grant sequence and final inventory. The [regression test](../../../../../../../../test_driven_correlations.py) includes the three measured N book digests.
