# Can a longer signed history replace the mark?

**2a and 2b · level-indexed repair v0.1 · bounded Level 202 opening 1486.**
The final law remains open. Use the same command one, first clearance,
zero route and shift, thresholds 113 and 118 and observers as in the
[first purchases](README.md). Hold the total grant fixed within a pair.

## Change only four grants

| Purchase | 21 | 38 | 10 | 3 | 8 | 19 |
|---|---:|---:|---:|---:|---:|---:|
| A | 8m | 8m | 8m | 8m | 0 | m |
| B | 7m | 8m | 8m | 7m | 3m | 0 |

Observer 8 pays 19, 21 and 3 in rotation. Three more issues there
can replace one grant at each neighbour. Matching totals alone need
not preserve order. Exploratory payment recurrences at m = 30, 60,
90 and 120 motivated the comparison. At m = 30 the two trials also
showed a jump of six in the raw marks. Retain that case as a control
for an instrument that sees only the remainder modulo four.

## Forecast for new purchases

Use m = 150, 210 and 330 in each receipt priority. Reverse the traversal
as an implementation check. No grant goes to 23 or 40.

* Predict full agreement between A and B on each of the four signed
  books of 10, 23, 38 and 40 through clearance. Require different marks
  of 19 reaching 40. Compare the receiver's marks with the ones 23
  knows at each corresponding payout.
* At 40 take receipts with indices 1 + 2m, 1 + 33m/10 and 1 + 46m/10.
  Each must prompt a return received at 23 before its next issue to 40.
  Date the receipts at 40 as in the [clock comparison](CONVERSION.md).
  At 23 divide the first interval between those three incoming returns
  by the total interval. With either of the two prices and arbitrary
  positive transmission delays, predict a ratio between 0.49 and 0.51
  for A and above 0.52 for B. Allow independent origins and scale
  factors in A and B.
* Separately test reconstruction from the clipped mark modulo four
  by taking the least nonnegative advance compatible with each new
  remainder. Keep any missed jumps. This is a proposed reduced input
  to a clock, with no change to the repair law.

Record every purchase, including a failure. Compare the full native
books and both endpoint histories with a second implementation.
No clock ratio or duration is an input to either repair.
