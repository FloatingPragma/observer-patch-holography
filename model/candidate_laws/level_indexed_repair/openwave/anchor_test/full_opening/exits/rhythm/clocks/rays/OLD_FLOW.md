# Fixed prices on the second flow

**2a and 2b · OW-03 and OW-26/27.** The [earlier supply experiment](../../second_flow/README.md) also tests the [stationary interval assumption](PREDICTIONS.md). Here use only the signed contacts at **2, 33 and 32** in its own repeats. Use local cuts after the first 1,200 postings, then take two successive blocks of the lengths forecast from 18 by the [earlier reader](../../second_flow/read.py). It checks both words at all workers. These cuts have no common time origin. We ask what happens if one block at each station spans the same stationary interval.

Hold the initial preparation and priority fixed. For each supply let T be the number per door at 0, and s the rate capped at $26/51$, using the cap also on prepayment. The [replay](old_flow.py) checks all 28 records, including the held half-strength trial of the original experiment. Each signed contact count with positive baseline is T times a positive constant times $1+\rho s$. The coefficient comes from the payer for a receipt and the issuing worker for an issue.

| Station | Range of slopes of the signed counts |
|---|---|
| 2 | 0 through 21/52 |
| 33 | 6/13 only |
| 32 | 7/13 only |

Allow each observer a separate fixed nonnegative price for every sign and contact, requiring positive total duration. The resulting duration at each station still has the same form. Its slope is a weighted mean in that station's interval. Those intervals are disjoint.

Divide the squared durations by $T^2$ and the station gains squared. The matrix on any three distinct effective supplies has entries $1+2s\rho+s^2\rho^2$. It is the product of the Vandermonde matrix in s, the diagonal matrix with entries 1, 2, 1 and the transposed Vandermonde matrix in the three slopes. All three factors are invertible. This contradicts rank at most two in the fixed-radius stationary comparison. No common price per event is needed.

The [timing control](../../second_flow/FUEL.md) moves the same fuel to different dates and can change the count ratio. Keep the comparison inside the recorded repeats and on the original schedule. Independent evidence for the duration of those repeats is still needed.

Run **python3 -IBS old_flow.py** here.
