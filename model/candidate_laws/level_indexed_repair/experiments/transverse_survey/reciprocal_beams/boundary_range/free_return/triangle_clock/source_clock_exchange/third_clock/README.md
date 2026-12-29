# One receipt at a third observer encloses the source clock and four face tours

On bounded Level 202 opening 1503, placement 11, observe the two consecutive receipts at 0 that bracket the triangle survey. Observer 25's own receipts **1939 and 1940** enclose both. Between 0's receipts, observer 15 goes from **1868 to 1879**. Each statement uses a carried clock mark in each direction. In any strictly causal assignment of dates these three *dated spans* obey

**span at 15 (11 gaps) < span at 0 (1 gap) < span at 25 (1 gap).**

The times belong to the observers. Converting spans to proper durations at different homes needs an independently established rate correspondence. Assigning one equal-duration credit to all three in one stationary description fails this comparison. A measurement of just the enclosing 25 gap, converted into 0's own units, would give an upper bound for the named gravity test. [All measured brackets](readings.json) · [Native fronts](fronts.json.gz)

| Bounded 1503/11 | Latest peer mark known at 0's 1922 | First peer receipt covering 1923 | First peer receipt covering 1922 | Latest peer mark known at 0's 1923 |
|---|---:|---:|---:|---:|
| 15 | 1867 | 1886 | 1868 | 1879 |
| 25 | 1939 | 1940 | 1940 | 1939 |
| 30 | 1822 | 1848 | 1823 | 1836 |
| 47 | 1842 | 1868 | 1843 | 1854 |

All 6,426 working homes enter the ticket survey. **379 distinct peers** return a one-credit outer bracket using fresh marks on this preparation. The largest contained span is 13 gaps at 30. The two installed reader slots accept 0 and one odd register. We physically moved the second reader on matched resets to **all 192 eligible odd homes** with a one-gap fresh outer bracket or at least eleven contained gaps. Three enrollments repeated on 1502/11. Every source clearing and all **12,480 single-grant histories** reproduced the registered books. The 30 comparison uses the linked local tickets. Muting either direction of mark transfer in the reader removes the two-sided timing certificates. Stale or unanswered marks stay censored in the fresh comparison.

The lowest-numbered one-gap witness, 25, gives a **two-gap** envelope for the registered source interval on **all sixteen** comparison placements at opening 1502. On the eight odd-parity placements (an odd number of selected switches) there is no one-gap outer envelope at any home using fresh marks from the enrolled flights. This tests the transfer of a proposed timing instrument across preparations. It does not establish a physical length or a universal duration per credit. [Registration](PLAN.md) · [Independent survey of local books](survey.py)

## A stronger area test on those same two receipts

At 0's 1922 an identifiable payment arrives from 3. At 1923 one arrives from 7. Follow the actual issued and received tickets between them. A later issue at the same intermediate home is ordered after its earlier receipt by that home's journal. One chain of 72 payments completes **four** tours of the three surveyed homes. Each tour starts and ends at 47 and visits both 13 and 51. They end at 47's credits 1846, 1851, 1852 and 1854. Some records persist from one grant to the next. A second chain uses 116 payments. Between its first and last visits to 47 it traverses sides **a = 47–13 five times, b = 13–51 three times, and d = 51–47 seven times**. Each traversal is a causal chain with the stated endpoints. Its physical length, if assigned, is at least their separation. [Ticket certificates](paths.json.gz) · [Route verifier](itineraries.py)

Let the same Euclidean triangle and the 0–47 distance R stay fixed over these histories. The whole-path speed bound in 0's units must apply to the particular 116-payment causal route, including every cross-grant continuation, and stationarity must last for that whole interval. The [earlier single-tour calibration](../README.md) alone does not establish those premises for this route. Then its source clock interval D₀ obeys **cD₀ ≥ 2R + 5a + 3b + 7d**. The records establish the path regardless of that stationary interpretation.

For triangle area A let x, y and z be the semiperimeter minus a, b and d. Heron's formula gives A² = (x+y+z)xyz. The observed weighted length is 10x+12y+8z. Split it into the four nonnegative terms (12/5)(x+y+z), (38/5)x, (48/5)y and (28/5)z. Their product is (612864/625)A². The arithmetic–geometric mean inequality therefore gives **(5a+3b+7d)² ≥ (16√612864/25) A**, with coefficient about 501.028. [Finite proof](ThirdClock.lean)

On 1503/11, identifying the six response readings with the entire area that carries the entropy change at fixed proper volume gives ηA ≥ 4 ln(3). With Einstein normalization η = 1/(4ℓₚ²), this requires

**D₀ ≥ 2R/c + 93.8454 Planck times**, rounded down.

On all sixteen 1502 placements the source gap contains three complete tours. The separate weighted ticket chains yield an area coefficient of at least 16√240219/25 on every odd-parity placement. With the earlier positive mean odd area budget ln(3)/(2η), the RMS of those eight source gaps is therefore **at least 26.2530 Planck times** at this normalization. That group test uses the mean budget. It needs no assignment of individual areas from the six responses. [Area and entropy premises](../../ranging/source_pair/units/README.md)

A physical upper bound at 25 below the named 1503 threshold, converted to the source frame, would exclude this combination on the same run. The receipt counts alone admit a positive rescaling of every assigned duration. They leave the absolute test open. They do not yet measure the active gravitational mass, the proper area or inverse-square attraction.

Run `acquire.py` under the simulator interpreter with `-IB` for the native re-enrollments and `python3 -ISB read.py` for the ticket and bound checks. Run `lake env lean <path-to-ThirdClock.lean>` in the repository Lean environment for the finite inequalities.
