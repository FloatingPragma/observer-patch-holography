# Can four homes repair the chart by changing their clocks?

**2a · The four histories.** On each of the four 320-home
Loom settlements, commitments at homes 0, 126, 163 and 314
have a simple order. Around that cycle the first imports
take 11 local labels. Across it they take 20. Both receivers
0 and 319 can check all six pairs in both directions.

**2b · A limit on a physical interpretation.** Allow every
event a free time. Give each home a fixed position, a fixed
send delay and a fixed receive delay, all unknown. In a flat
optical chart of any dimension these choices cannot reproduce
even 32 of the comparisons below as direct signal cones.
A round two-sphere fits the entire order on these four homes.
So does a flat square if waiting depends on the pair.

The [32 measured signs](DIMENSION.md) that force a third
direction concern a different selection and allow motion.
Here the question is what one can explain by retiming fixed
positions. [Fresh choices and loop reports](PHASE_COPIES.md)
give a separate reason to question whether every missing
import actually bounds physical signals.

[Recommit a meter](four_homes.py) · [Checks](test_four_homes.py)
· [Inequalities in Lean](FourHomes.lean)

## Which records change?

Use the two complete deliveries for each L2 history in the
[manifest](manifest.json), SHA-256
`e3258697510fb6aa50601e39b25d72e198b694b72623e49ffa0cb7fb54b80902`
with LF endings. Rebuild the [active prefixes](journal_range.py).
Each uses the previous prefixes of the same home and its three
neighbours. Use only these references in this order.

Every row below applies to all four homes. An adjacent home
means the next or previous member of the selected cycle.
The labels come from the respective homes. Subtracting them
does not measure elapsed time.

| Launch labels | Compared at | Required reading | Directed pairs |
| --- | --- | --- | ---: |
| 1, 13, 25 | Each adjacent home 12 labels later | Includes the launch | 24 |
| 1, 19 | The opposite home 18 labels later | Omits the launch | 8 |

This is a retrospective search. Fix 0, seek an opposite
home at lag at least 20 and two more each at most 11 from
both, themselves at least 20 apart. The four histories use
the same wiring. The gaps leave room to shift any pair's
lag up or down by one. We use commitments even when no
hand sign was measured. This comparison therefore concerns
the full commitments, including silent hand readings.

For example, change one electric closing at 0 in write 1
by one meter standard deviation. Change the same reading
in the partner's copy. Hold the remaining payloads fixed.
At 126 and 314 the commitments at 13 change. At 163 the
commitment at 19 stays fixed. Repeat separately on every
incident seam and every launch in the table. The closing
error in [Loom](law.py) has full Gaussian support and no
feedback. The perturbation changes neither the stop nor a
later detector value. It tests which later commitments
depend on the report. With the partner also holding it,
its earliest import can move forward by one label.

Across 192 replays, all 288 required changes and 96 required
absences hold. These are sensitivity tests on delivered
data. There were no second emissions on the original runs.
Counting potential paths through contacts and shared loops
as in the [moving hand comparison](MOVING_HAND.md) adds
**all eight** missing arrows in every history. The following
proof then loses its upper bounds.

## Eliminate the times

In a common conformal chart set light speed to one. For
different homes i and j test the exact rule
\[
 i\text{ reaches }j \quad\Longleftrightarrow\quad
 t_j-t_i\ge d_{ij}+p_i+q_j .
\]
Here \(d\) is ordinary Euclidean distance, \(p_i,q_i\ge0\)
are fixed send and receive costs, and times can vary freely
from event to event. This includes fixed comoving positions
in a flat slicing with zero costs. Constant proper delays
need not be constant conformal costs.

Shift every time at i by \((p_i-q_i)/2\). The equivalent
symmetric cost is \(D_{ij}=d_{ij}+a_i+a_j\) with
\(a_i=(p_i+q_i)/2\). Take a longest side of this cycle
in D, of length s. Call its endpoints A and B. Write x
and y for the costs to their respective opposites.

Start at A at 1, cross to B at 13, return to A at 25,
then cross to B at 37. The elapsed time must be at least
\(3s\). Start also at B and take the reversed route, ending
at A. The sum is at least \(6s\). These same four endpoints
can be paired differently. From A at 1 to its opposite at
19 and back to A at 37 both comparisons are absent. The
time difference is less than \(2x\). The other pair gives
less than \(2y\). Adding cancels every endpoint time and gives
\[
 3s < x+y .
\]

### Why arbitrary fixed endpoint costs still fail

Label the four positions \(X_0,\dots,X_3\) in cycle order.
The sum of squared sides minus the sum of squared diagonals
for d equals \(z^2=\|X_0-X_1+X_2-X_3\|^2\).
For each i, let \(u_i\) be the sum of its adjacent distances
minus its diagonal distance. Then \(u_i\ge-z\) by the triangle
inequality, expressing the diagonal vector as the sum of
the two incident side vectors and a vector of length z.
Opposite u values sum to at least zero by the two routes
around the cycle.

Put \(P=|a_0-a_2|,\ Q=|a_1-a_3|\) and let U,V be the
corresponding sums of the a values. Adding endpoint costs
changes the squared difference to
\[
 z^2+P^2+Q^2+2UV+2\sum_i a_i u_i .
\]
On each opposite pair, factor out the smaller a. The
remaining contribution to the sum is at least \(-zP\) or
\(-zQ\). Since \(UV\ge PQ\), the difference is at least
\((z-P-Q)^2\). Hence
\[
 (x+y)^2\le2(x^2+y^2)\le8s^2 ,
\]
contradicting the two routes.

**Resolution.** Allow every signal cost an error of at
most \(2r\) in either direction. A position error at most
r at each event suffices for that allowance. The paths now
give \(3s<x+y+10r\), so \(r>(3-\sqrt8)s/10>0.017s\)
for positive s. This bounds the tolerance needed to retain
the chart. It gives no measured velocity. [Lean](FourHomes.lean)
checks cancellation, the coordinate identity, the endpoint
inequalities and the rounded tolerance implication. The
map from the histories to those hypotheses is given above.

## Two constructions that fit all the intermediate labels

On a sphere of radius one put the four homes at
\[
 (b,0,0.1),\ (0,b,-0.1),\ (-b,0,0.1),\ (0,-b,-0.1),
 \qquad b=\sqrt{0.99}.
\]
Give every label a step of 0.15 in optical time. Use shortest
arc length. Adjacent dot products are −0.01 and opposite
ones −0.98. Rational upper and lower cosine sums through
degrees 16 and 18 place the respective angles strictly
between 10 and 11 steps and between 19 and 20 steps.
Thus all 325,792 comparisons with increasing labels on
these four histories agree. Swapping the second and third
addresses gives 21,744 errors. These counts include local
comparisons. The fit uses both lags and gives no independent
evidence of curvature.

Alternatively, use one time unit per label on a flat square
of side 10.5. Add a wait of 4.5 only to diagonal trips.
The diagonal now costs \(10.5\sqrt2+4.5\) between 19 and
20. Neither construction extends here to a claim about
the remaining 316 homes. Independent ranging, a reading
that locates the detector and a test for selective waiting
would be needed to distinguish these alternatives.

~~~sh
python -B -m model.candidate_laws.unison_loom.four_homes
python -B -m pytest -q model/candidate_laws/unison_loom/test_four_homes.py
~~~
