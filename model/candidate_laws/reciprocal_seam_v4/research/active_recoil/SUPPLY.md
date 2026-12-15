# What survives cancellation of the electric cost?

**L and R predict the compensated reading from two charged
motion records.** The prediction agrees with a separate run
in which one moving lower pays the full tip increment. The
simple average of the two prices misses by more than .001.

| Engaged supplies per tip | Motion interval | Donor work interval |
| ---: | ---: | ---: |
| 0 | .157667215 to .157667221 | .15757 to .15775 |
| 2 | .074333879 to .074333891 | .07425 to .07442 |
| 1 | .117298577 to .117298585 | .11721 to .11738 |
| 3 | Work only | .02998 to .03018 |
| 4 | Work only | −.01428 to −.01409 |

Intervals enclose the two simulated readings in phase units
above parked storage per matched count. Three and four use
the same input as two. Those last two entries measure mean
work on a prepared donor. The donor need not occupy a single
line at either setting.

## Which transfer actually pays the tip?

**1 · Substrate.** Take the [aligned difference output](../port_crossings/README.md)
at source drop 18. Use separate replicas with third-port
bias zero at every receiver and donor contact. This leaves
the original matrix unchanged. Each tip has four independent
[neutral rails](../matched_supply/rail.py) of length one. Leave
the unused rails parked. In an outer bank each engaged rail
moves its lower from position zero to one when the tip fills,
and back when it empties. Reverse both assignments in the middle.
The [implementation](compensation.py) applies the matching rule
to each rail separately. Simultaneous writes and their coherent
reversal are supplied operations.

The outer rail changes the first field from −3 to zero.
Its remaining fields stay fixed. The tip's first field moves
from zero to 3. Thus one rail removes 9 from the sum of
squares when the tip adds 9. The other tip changes sum to
zero. The middle has opposite increments. At nonzero third-port
bias f the outer first link instead adds 9 + 6f while the
complete tip continues to add 9. The first-link matcher fails.
The [control](test_compensation.py) keeps both orientations at
f = −2, −1, 1, 2, 3. Equality of net costs alone would miss this.

## How do the receivers make the prediction?

**2a · Observer measurements.** Each side measures the
[two frequencies](MOTION.md) on the ordinary input with
zero supplies. Repeat with two and interchange every donor
home and tip by X. Use independent blanks at each setting.
Infer prices a and b and intersect the two gain intervals.
Only after computing the forecast, compare the two paths I
and X on fresh copies. Send the sum output into the guide with
one supply. Keep the difference as a refusal. The model
accepts .99903045 of these comparisons, conditional on the
earlier source and junction flags.

On the selected angular channel write the outer matrix as

    M(d) = [[g, −h], [−h, g+d]],     d = (1−n) 9/108

with n engaged rails and h the positive exchange coupling.
The [bearing calculation](../port_motion/ORDER.md) fixes the
channel. The inverse uses no value for h or d. Interchange
gives X M(d) X = M(−d) + dI. Hence b = a−d for the
first setting d = 9/108. The sum output has equal home
and tip coefficients and lies on the lower line z = g−h at
zero net cost. The characteristic equation gives

    (g−a)(g−b) = h²,     z = g−√((g−a)(g−b)).

Here both lines are positive and below g. This follows by
substitution of h²/g² = (1+1/√5)/2. The motion reader
returns magnitudes and cannot establish the sign alone.
The independent signed donor meters resolve it in the first
three rows. The [Lean identities](Reading.lean) also give
(2g−a−b)² − 4(g−z)² = (a−b)². A nonzero split therefore
rules out the arithmetic mean. Increase either reading to
increase z. Increasing g decreases z since the arithmetic
mean of g−a and g−b bounds their geometric mean from above.
Evaluate these corners with a numerical allowance of 10⁻¹².
The two forecasts lie within .117298576 to .117298585.

## Can an extra supply reverse the measured work?

**2b · Shared records.** Match source flags, side, supply
count, sum or difference, and local exposure since the kick.
On separate copies read the exchange odd rate, tip occupancy
and low-cost endpoint of each of the four rails. Each read
samples the complete donor, summed over bearings. With the
[neutral calibration](../pair_guide/plan.py), multiply these
rates by 2g, 9 field units and −9 field units per rail.
Compare the sum to motion on each side. The ledger also keeps
the change from the original donor, including the refused
output weighted by its probability, about .00140924 phase units.

With the same exchanged donor as for two rails, predict each
extra rail's contribution from the tip count. The predicted
work intervals are inside .02999 to .03015 and −.01428 to
−.01410 respectively. Both intersect their fresh readings.
The negative work is relative to the loaded supplies. Returning
them to their original condition costs work.

Use the [motion sample size and error rule](MOTION.md) for a
separate family of fewer than 4096 marginals. Weight the
individual rate errors by absolute coefficients at every
calibration corner. The two-supply swap preserves unwanted
weight. Conditioning on the sum can increase its bound by
at most the reciprocal success probability because X preserves
the angular channel and the sum removes its odd component.
The blank cancels independently at each setting. After the
ramp the occupied columns have a combined norm below 5 × 10⁻⁷
outside the negative lines.

These are internal comparisons on a declared apparatus.
The price at one supply depends on the port coupling and the
choice of clock. A common charge offset is invisible to the
comparison. No inference here fixes a laboratory mass scale.
