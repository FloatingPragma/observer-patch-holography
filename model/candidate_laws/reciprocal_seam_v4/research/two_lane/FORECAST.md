# What must the two receivers hear?

Use the records made by [training](training.py) with seed 1669.
All prices are angles per continuing record. The two work
intervals include store and field changes.

| Receiver | Price | Neutral exchange |
| --- | --- | --- |
| L | .78355390466 to .78708320054 | .78539816236 to .78539816502 |
| R | .78365061488 to .78717990596 | .78539816170 to .78539816437 |

Use unrounded endpoints from the replay. For each receiver take
the price midpoint m and exchange midpoint g. For k in 1, 3,
5, 7 and 8 set d = 2 sin(π k/16) and E = hypot(m,d g).
At each t in 1, 3 and 7 predict the two signed differences

    cos(t E), (m/E) sin(t E).

Reverse the cosine detector order for R. Allow each component
t hypot(halfwidth(price), d halfwidth(exchange)) + 2 ERROR.
For example L at wave 3 and count 7 must see −.35612414 and
+.62506237 within .012364. R at wave 8 and count 1 must see
−.18435444 and +.43955593 within .001776. Reject the transfer
rule if any of the sixty components fails. Use seed 1693 in
receiver, wave, count order and repeat with the double turn
on B removed during exposure on the same initial stock.

For the position test apply the same repeating seat phases
i raised to (j² + floor(j/3)) to the filled and disturbed
guides, with j starting at zero in bank, cell, lane order.
Read the full real comparison table at five on fresh copies.
Predict every excess occupancy at counts 6, 9, 15 and 26,
using the gain of that receiver. Allow 130 ERROR for table and
sighting counts plus 6 (t−5) halfwidth(exchange) for propagation.
Compare against using the diagonal alone.
