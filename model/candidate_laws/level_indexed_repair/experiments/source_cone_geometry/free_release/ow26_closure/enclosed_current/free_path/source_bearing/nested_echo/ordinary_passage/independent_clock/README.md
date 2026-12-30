# A passive timing comparison on observer 35’s unchanged flight

Can records already made by someone else tell observer 35 which of its two successive arrival gaps was longer? On the source‑5 / 96 passage, observer 35 receives the three identified payments from 52, 56 and 18 on its local pages 4, 6 and 8. Call the first interval A and the second B. These are successive receipt ticks at 35. Their physical durations are the question. The original 36-transfer science flight and 33-transfer pilot are intact.

Observer 56 supplies a reference interval P between its first and second receipts. Observer 52 supplies Q between its second and third receipts. Using only reciprocal tickets and local book order, the observers can trace the following sequence.

| Order | Reading |
| --- | --- |
| 1 | 52 receives its second payment and sends to 35 |
| 2 | 35 records the first target arrival and sends to 56 |
| 3 | 56 receives its first payment. While waiting for its second, 37 receives two payments |
| 4 | 56 receives its second payment and sends to 35 |
| 5 | 35 records the middle arrival and later the last arrival |
| 6 | 35 sends to 52, which records its third receipt |

Thus **P < A and A + B < Q** for every strictly causal dating of these books. This statement requires only the durations of these particular intervals in a common comparison. It uses no clock synchronization, uniform tick rate, or constant travel time. At 37 another complete receipt interval fits inside P. The same numerical receipt increment at these three homes represents nested intervals on this flight. Comparing all 37 other observers’ books finds no individual receipt interval entirely inside B. Home 79 brackets the whole triple. The two receipts at home 33 both follow the final arrival. The no-pilot control retains the science flight but has neither the 52 nor the 56 arrival at 35. [Original signed books and funding cuts](../books.json.gz)

## How much timing information survives?

For the realized reference ratio **k = Q/P > 1**, the exact range is **0 < B/A < k − 1**.

For an independently calibrated pair with k at most 2, the last interval at 35 must be shorter than the first. For k greater than 2, the same signed books admit a shorter, equal, or longer final interval. Without the calibration every positive B/A is possible. In particular, two nested receipt counts can establish inequalities even when they cannot decide this sign. The comparison uses the existing combined books of the named observers. Delivering those books to 35 would be an additional operation.

**Why the range is sharp.** On the 138 signed flight entries choose any strictly positive values for the four quantities P, A−P, B and Q−A−B. The archive supplies four limiting assignments giving a unit value to one of these quantities and zero to the others. A fifth assignment gives one to each. Each assignment dates **every** page, respects every signed causal edge, and spaces the receipts of every observer other than 35 uniformly in that observer’s own units throughout these flight books. The fifth assignment is strictly increasing along every edge. The four boundary assignments allow ties and are used only to establish the limits. Subtract the smallest of the four desired quantities from each. Use that smallest quantity times the strict assignment, then add each remainder times its corresponding boundary assignment. The resulting assignment has exactly the requested gaps and is strictly causal. Each observer’s phase is free. This proves sufficiency without a synchronized origin or a timetable for relays. Necessity follows from the signed sequence above. At fixed k, choose P=1 and any A strictly between 1 and k/(1+B/A) to attain each allowed ratio. The data cover the flight after the science purchase at 9 through both landings.

The positive sign previously derived for 35 assumes a common clock that weights local operations and stationary directed transmission. The passive comparison identifies a rate test for that assumption. A reproducible determination of Q/P at most 2, transferred to these specific purchases, would exclude that class on the credited records. Comparing the uncalibrated counts of one receipt each would miss the strict nesting. [Conditional sign from the cross-source records](../clock_sweep/higher_dose/signed_clock/source_transfer/)

## Does the preceding source purchase already calibrate these references?

The actual 96-unit source purchase on this opening provides an independent set of signed comparisons before the pilot. Observer 79 also brackets the whole target triple. On the source purchase, 79’s receipts 9 and 10 fall strictly between 56’s receipts 12 and 13. On the flight, 56’s receipts 1 and 2 fall strictly inside 79’s receipts 1 and 2. The nesting **reverses**. If each observer’s successive receipts take a uniform duration within each preparation, the complete source books give **7/8 < period(79)/period(56) < 1**. The flight gives **period(79)/period(56) > 1**. Even independently chosen clock origins cannot transfer this source calibration to the flight. The numerical transfer fails on measured timing relationships, with no stationary travel assumption.

At 52 and 56 the source books already rule out a uniform receipt clock for both at once. Five successive intervals at 52 enclose three at 56; at a different cut three at 56 enclose seven at 52. These require a ratio period(52)/period(56) both greater than 3/5 and less than 3/7. Repeating the comparison with 37 as the inner reference also fails to supply a transferable ratio. These are preparation controls for using the source readings to calibrate the flight. The single realized flight gaps P and Q remain well-defined comparisons. [Source purchase books](../../../../../projected/neighbours.json.gz)

Run `python3 -IBS read.py` and `python3 -IBS source_control.py` here. The verifier checks the four boundary assignments and the strict assignment exactly with integer arithmetic against the paired payments, local order and all other clocks. Dates in each [witness](witnesses.json.gz) are in sorted (home, local page) order, divided by that witness’s positive scale. Their numerical origin is free.
