# Which of the arrival gaps does the clock comparison determine?

**2b · Two travel times fit the same books.** Take the [seven local clocks](ADJUST.md). At 7 the interval from receiving 16's payment to receiving 18's can be one unit or as little as one issue spacing $\tau=1/1536$. Both choices keep every specified send date and all the other five observers' clocks. Every intermediate choice fits as well.

## New payments first

Apply the seven calendars without further changes to the [eight U57 interventions](../../loop_work/README.md). They admit all 304,232 matched deliveries through settlement. At 29 the payment from 16 arrives at credit count 240 or 241. One mixed preparation puts a receipt between the payment and its reply, the other puts none there. Both admit the earlier prediction $5-\tau$ from that receipt to the issue back to 16. This compares dates assigned to ordinary receipts. Neither the duration nor the clock unit was observed separately.

## A change a reader can make on arrival

For $0\le d\le 1-\tau$, add d to the proposed flight in each direction between 16 and 7. When either receives from the other, add d to that receipt's date. This needs only the current door. Keep all other dates on the seven calendars, including every send. At 7 the gap to 18's payment shrinks, while the interval from 18's payment to the reply to 16 is still three.

| Reading or assignment | d = 0 | d = 1 − τ |
|---|---:|---:|
| Flight between 16 and 7 | 2 | 3 − τ |
| Gap at 7 between 16 and 18 | 1 | τ |
| Gap at 16 between 7 and 29 | 1 | τ |
| Three receipt gaps combined at the U53 comparison | 1 − τ | 0 |
| Six flights combined at the same comparison | 1 + 2τ | 3τ |

The last two rows use the [oriented sums](../../loop_work/BOUND.md). Only the gap at 7 in the three-gap sum changes. Taking the two alternatives for each early record, 72 intervals at 7 per list pass. For the full order the dated windows are finite, with other dates free. Each constraint is a linear equality or strict linear inequality on dates and d. Interpolating two solutions preserves all these conditions. Thus there is a continuous interval of solutions, with no change to registered payment counts, prices calculated solely from those counts, or the relative phase of the specified sends. We make no claim that the interval is maximal.

Across the 62 earlier lists and eight U57 lists the checks cover **3,088,430 matched payments** at each endpoint, including repeated prefixes. A work comparison that relies on the gap being one needs that premise independently. The six-flight sum stays strictly positive on this family. A negative signed work sum on those same contacts would still fail for any positive conversion with fixed additive endpoint delays. A useful additional test would bound one of the two changing arrival gaps with a separate calibrated signal. Measuring only the three-unit interval after 18's receipt cannot distinguish these two assignments.

Run `python3 -IBS adjust.py` for the first endpoint on the earlier lists and `python3 -IBS vary.py` for both endpoints at U57 and the second endpoint on the earlier lists. The [order calculation](vary.py) changes the flight on the entire history, including outside the dated windows.
