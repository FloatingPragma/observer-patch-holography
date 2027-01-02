# Can a relay price a wait by counting receipts?

**2b · Level-indexed repair v0.1.** On the complete Level 4 books with stock four and ordinary receiving priority, assume each payment takes one common positive flight time. Then **two relays with the same number of intervening receipts must spend different amounts of time waiting**. Even an arbitrary nonlinear table of waits fails. The comparison holds separately on [seed 1477](../1477.json.gz), the opening used for the [26,608 echoes](../../../../common_readings/dispatch/README.md), and [seed 20270131](../20270131.json.gz). The relays can be two visits to the same worker.

## Which readings conflict?

Use the [eight-report comparison](../README.md). Each report lasts from the author's actual issue to the first receipt delivering the mark. Each intermediate relay counts its additional receipts $k$ between first learning the mark and issuing the matched payment. A zero count allows a positive wait. Use any common comparison of durations respecting strict local order and paid causality. There is no requirement of equal time per receipt.

In each group, the first four reports (P) overlap at their three joins. The last four (Q) have gaps there. P starts before Q and ends after Q on the same observer A's book. Thus the sum of P durations exceeds the sum of Q durations. These are comparisons of separate transmissions. In the table the first issue is given by A's credit and the final observation by the B mark displayed and A's intake close. The differences count intermediate reissues in P minus those in Q for $k=0,1,2,3$. Higher differences vanish.

| Seed | A, B, C | First issue | Last B mark at A | Flights P, Q | Reissue differences |
|---|---|---:|---|---|---|
| 1477 | 0, 151, 8 | 3025 | 1395 at 3083 | 74, 84 | −18, 5, 3, 0 |
| | 50, 151, 7 | 2976 | 1466 at 3001 | 62, 76 | −17, −2, 5, 0 |
| | 194, 151, 25 | 1631 | 1077 at 1681 | 52, 46 | 5, −2, 4, −1 |
| 20270131 | 8, 194, 25 | 3065 | 2371 at 3086 | 36, 42 | −8, 2, 0, 0 |
| | 194, 32, 151 | 1641 | 1828 at 1668 | 24, 24 | 0, −4, 4, 0 |
| | 200, 781, 8 | 1289 | 569 at 1321 | 46, 42 | 6, 2, −4, 0 |

**20270131.** Write $f>0$ for one flight and $w_k\ge0$ for the proposed wait. Add the three strict inequalities. The longer side has two fewer flights and two fewer zero-count waits. All other wait counts cancel. This would require $-2(f+w_0)>0$. As a control, drop the first, second or third comparison. The respective prices $(f+w_0,f+w_1,f+w_2)=(4,2,3),(2,9,3),(2,9,10)$ with $f=1$ satisfy the other two inequalities in each case.

**1477.** Take the first two comparisons once each and the third three times. Add three times the [earlier five-echo inequality](../../relay/README.md) on the same books of 0, 32 and 781. There $S-R$ has 40 versus 42 flights and reissue differences $(6,-1,-7,1)$. It exceeds the sum of ten additional enclosed flights. The combined reissue differences are $(-2,-6,-1,0)$. With the enclosed flights the longer side has 42 fewer flights. The resulting requirement is

$$-42 f-2w_0-6w_1-w_2>0.$$

The earlier echoes matter. Without them even all 40 strict P versus Q comparisons in that archive allow $f+w_k$ of 6, 16 and 59 for zero, one and any larger count respectively, with $f=2$. These controls apply only to the displayed duration inequalities. They do not assign dates to the intervening events.

## How different must equal-count waits be?

Allow a separate repeatable flight duration for every directed link, in $[m,M]$ with $m>0$. Cancel repeated links across the first three weighted comparisons on 1477. There are 137 positive and 143 negative flights left. Add three copies of the earlier bound, which after cancelling only identical tickets adds 37 positive and 49 negative flights each. On 20270131 the three comparisons leave 51 and 53. Thus the wait table fails whenever $M/m\le290/248$ on 1477 or $M/m\le53/51$ on 20270131.

Even allowing unrestricted nonnegative waits, match every positive wait to a negative wait with the same $k$. The differences above guarantee enough partners. Discarding the extra negative terms can only increase the sum. Hence **some pair of equal-count waits differs by more than** $(290m-248M)/386$ on 1477 or $(53m-51M)/94$ on 20270131. The denominators count positive relay terms with multiplicity. With common flight time the bounds are $21f/193$ and $f/47$. The comparison does not identify the pair. A separate duration reading at the relays, such as a calibrated phase advance from first receipt to reissue, could test the spread directly.

The selection is retrospective. Priority can change the route supplying a first mark. Relay identity, local order or stored capacity can still affect waits. Fixed flights with variable waits remain possible. No distance, physical clock rate or gravitational response is inferred.

Run `python3 -IBS check.py` to verify both archives, all six comparisons, controls and cancellations, using the cited five-echo lemma. Run `python3 -IB check.py --native` with NumPy and a C11 compiler to check that lemma again on settlement. [Replay the two complete archive acquisitions](../acquire.py).
