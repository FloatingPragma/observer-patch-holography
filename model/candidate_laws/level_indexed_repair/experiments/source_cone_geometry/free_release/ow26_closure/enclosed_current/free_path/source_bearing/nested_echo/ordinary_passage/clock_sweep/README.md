# Can one clock calibration also measure the same signal distance?

On a bounded Level 202 patch, observer 9 launches a grant after observer 5 funded 96 units. Other observers make ordinary purchases during the flight. Observers 18 and 35 can compare each payment with the corresponding arrival using the numbered door and receipt. The scientists can ask two different questions of the very same books. Can their clocks date the matched events in causal order? Can those dates also describe a signal taking the same time between them on repeated trips?

## The clock the observers actually read

On the preserved flight, observer 35 receives four times, from 18, 52, 56 and 18. At the last three arrivals its local credit count advances through 33, 34 and 35. Its installed three-position modular pointer reads 0, 1 and 2. Both gaps last one step on that dial. A duration assigned to a gap in a shared physical reconstruction needs an additional comparison. The laboratory can read the signed order of all payments. It supplies the source preparation, initial inventories, funding and triggered purchases. The results concern this patch and these two observers. [Initial passage and control](../README.md)

| Calibration and trial | Observers’ result |
| --- | --- |
| Give every receipt a constant period, chosen separately for each observer | A single ordinary intervention already excludes every pair of such periods. Across all 63 single-unit trials, the longest admissible credit interval at one or both observers must exceed twice the shortest there. Every spread strictly above 2 is sufficient for causal order with freely varying intervals. |
| Freeze the first incoming-door clock fitted on four preparations | It respected the signed order on 19 of 60 previously untested cuts. A separate forecast allowing bounded variations respected 58 of 60. Three repeat cuts reproduced their original books exactly. |
| Refit on the single-unit trials, then double the purchase | Two distinct pairs of door weights survived among the 4,096 pairs tested. Each subsequently respected every measured causal order on 63 of 63 doubled purchases, covering 6,937 paired payments. At 35 they assign the last gap durations three and four times the preceding gap, respectively. An independent phase measured at those three arrivals would distinguish them. |
| Ask those same clocks to support a constant positive travel time in each direction | Any round-trip sum strictly between zero and one calendar unit fits the joint books of 124 of 126 trials. Each of the two remaining doubled purchases excludes a constant outward travel time even when its return time and all relay waits are free. |

The first spread bound follows from three signed comparisons. On funding at 7's first receipt, two consecutive credit intervals at 18 fit inside one interval at 35. Two at 35 fit inside one at 18. If their respective lower periods are $p$ and $q$ and their common maximum spread is $K$, then $2p<Kq$ and $2q<Kp$. Hence $K>2$. All other order constraints on the same records permit every larger spread. The [Lean proof](NestedCreditPeriods.lean) verifies the necessary bound. The [exact reader](read.py) establishes sufficiency over all the books by enumerating causal cycles, and checks rational clock assignments on the full measured credit order. [Frozen single-unit test](PLAN.md) · [Frozen doubled-purchase test](higher_dose/PLAN.md)

## What the two trips must do under a common clock

The sharper result needs only two purchases. It applies to *every* time-independent assignment of incoming-door weights and more generally whenever just the two specified elapsed spans agree across preparations.

| One unit admitted at 18's first receipt | Two units admitted at 35's first receipt |
| --- | --- |
| On local pages 6 to 8, 18 sends to 35 and receives the answer. Call the whole gap $h$. At 35, pages 3 to 7 span the two receipts from 52 and 56. Call this span $g$. The outward and homeward transmissions together take $T$. The records require $h\ge g+T$. | The same two inlet types at 35 enclose both sends to 18 (pages 2 and 6). Their departure gap is at most $g$. Their arrivals at 18 (pages 3 and 5) are $h$ apart under the tested calibration. |

Under that calibration, **the second forward trip in the doubled trial takes at least $T$ longer than the first.** This comparison survives tied local dates: a strictly positive reference transit already excludes equal travel times. If the matched span at 18 can shrink by at most $e_h$, and the matched span at 35 can grow by at most $e_g$, the guaranteed difference is $T-e_h-e_g$. Its size in seconds is open. Both failed doubled trials have the same source preparation. This provides a control for any claim that a change in signal delay measures gravity. [Two signed comparisons and the exact implication](higher_dose/joint_clock.py) · [Propagation bounds](higher_dose/propagation.py) · [Measured queue control](higher_dose/queue_delay.py)

## Replay

From this directory run `python3 -IBS check.py` and `python3 -IBS read.py`. In `higher_dose/`, run `check.py`, `read.py`, `propagation.py` and `joint_clock.py` with the same flags. Each native `acquire.py` in the reference law's NumPy environment regenerates its committed books with the two service enumerations. [Next joint clock and distance trial](higher_dose/signed_clock/PLAN.md)
