# Can a sparse set of comparisons fix the clocks of a whole panel?

Test level-indexed repair v0.1. The final law remains open. The [six receivers](TRIANGLE.md) and the existing Level 3 and bounded Level 202 books suggested this calculation. Reserve a complete Level 4 opening before running it.

## 1 · Opening

Use placement one, seed 60919, four units at each working station and ordinary priority. From the opening contact list, station 612 with a radius-four panel gives 61 receivers and sources 76, 948 and 1572 by the [existing placement](mount.py). These addresses were checked on the unloaded graph. Use only these three labels. No further funding. Require complete settlement and the same fingerprint on reverse traversal. Keep each book through its first 120 entries, or its end. Check that the retained prefixes suffice.

## 2a · Enrolment

A close is the completion of every three receipts, starting at zero at that station's opening. Use closes 0 through 14. For each receiver subtract the centre's first two beacon groups from its own, giving labels \(x,y\). Expect exactly the 61 pairs with \(h=\max(|x|,|y|,|x+y|)\le4\). Refuse a missing or duplicate label. Predict group \(8-x-y\) for the third beacon. Use no physical distances from the contact list. The labels specify which readings to compare.

## 2b · Calibration and prediction

For differences of labels write \(s=\Delta x^2+\Delta x\Delta y+\Delta y^2\). Use local order and these comparisons alone to calibrate a static Euclidean description.

* Expect a path in one step if \(s=1\) and either both receivers have \(h=4\) or they have equal y. This gives 1,904 directed comparisons including the return directions.
* Expect no path in seven steps if \(s=48\). This gives 240 comparisons.

Require linked pairs to have elapsed time at least their distance and unlinked pairs to have elapsed time at most \(q\) times their distance, with independent increasing dates at every station. Minimize \(q\ge1\). This is a declared choice of reconstruction. Predict that the minimum is \(7/\sqrt{48}\) and that all minimizers agree, up to scale, on the 61 positions and 759 of 915 close dates up to a common origin. In units making adjacent distances one, expect the squared distances \(s\) and the date of close \(i\) to be \(i\) whenever \(m\le i\le14-m\), where \(m\) counts steps to the nearer end of the row at fixed y.

Test every other directed pair of distinct receivers with nondecreasing close indices. Limit the forecast to fixed dates. For an index difference \(k\), predict no path if \(k^2<s\), a path if \(48k^2>49s\), and leave the intervening band undecided. Remove every answer forced by transitivity of the calibration comparisons and local orders alone. This leaves **44,494 predicted paths and 50,308 predicted absences**. These comparisons share the same records. Check each against actual matched payments. Also report how many times the complete record violates the proposed fit on the chosen dates.

The earlier stock-two control should fail enrolment. A comparison without a paid path need not be physically spacelike. Distinguish the effects of allowing unreported influence, motion and different clock readings. Do not equate best fit with physical proper time.
