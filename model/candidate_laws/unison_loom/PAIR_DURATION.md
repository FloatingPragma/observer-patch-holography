# Can both hands run for a long time?

**On L2-7093 a choice at homes 5 and 7 changes a message
to home 243.** In both cases the last word tells 243 to
continue. Counting only changes of the last word misses
this possible signal. In contrast, for every home in the
four level 2 Loom settlements, either 32 or 224 can hear
all three neighbours at every relay and learn nothing about
that home's fresh choices in the first write. This holds
in both directions with the recorded choices outside the
affected region.

**The two clocks can move.** If the absence of a possible
signal in the test below means spacelike separation, a common
later reception limits the product of two functions of elapsed
time. Direct matching of the modular clocks fails one test of
this limit. An extra step of reach or a one percentage point
allowance in the sign probabilities makes it inconclusive.
The records leave physical time and motion open.

[Results](pair_duration.json) · [Messages](relay_words.py)
· [Clock comparison](pair_duration.py) · [Independent checks](test_pair_duration.py)

## What could the first messages tell a listener?

Use the [Loom openings and complete deliveries](manifest.json)
of L2-6093, 7093, 8093 and 9093. Receivers 0 and 319 compare
the active records. We also [verify delivery](../../archived_laws/unison/observer.py)
to 32 and 224, including their seals. Use the same initial loads,
ballots and appointment lists. The event at zero on each home
is its own opening commitment. The first hand reset there is a
preparation assumption. The next local label is one.

Consider a fresh change at B after its opening. Follow every
possible change of load through its appointments. Start with B
marked. When a contact touches a mark, mark both ends. Allow
either winner there, even at a split that was even in the
record. At untouched contacts hold the two comparisons fixed.
Outside the final marked region the loads agree by induction.
The other sign draws can be coupled by local address under the
independent draw law. This comparison assigns no meaning to the
order in which a generator produced the samples.

At each home the [consent rule](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/sphere.py) starts
with one bit for a vacancy and one for a double. Each exchange
takes the union with three neighbours. A speaker j therefore
sends each bit at relay r exactly when that kind is present
within r hops of j, starting at r = 0. Check the three incoming
words separately for all 23 exchanges. We grant a listener
access to these words as a test. The delivered records contain
the loads from which one can reconstruct them and the final
decision. The relay index measures no duration.

Let h be the distance in hops from j to the nearest mark.
Earlier reports agree. From h onward both bits must be present
in both alternatives under either of these sufficient tests.

* **Fixed exterior.** The actual nearest vacancy and double are
  each strictly nearer than h. Both lie outside the marked region.
* **Every exterior.** An integer proof forces each kind within h,
  including equality, for every joint assignment of all winners.
  A comparison may start with any such exterior. Keep that
  exterior the same on its two branches.

The [Lean proof](JointConsent.lean) gives the union rule,
persistence of each bit and equality of the whole sequence.
The [integer proofs](relay_cuts.json) use the
[contact inequality](JOINT_CONSENT.md) with one change. Give
the desired kind positive integer weights or zero and the other
nonpositive weights. If the opening score exceeds all possible
losses, the positive terminal sites contain at least one of the
desired kind. Use the greatest hop count to those sites as an
upper bound from any speaker. Each entry gives the speaker,
kind (−1 for vacancy and +1 for double), radius, surplus and two
lists of hexadecimal masks, positive then negative magnitude.
The lists give successive bits from the least significant in
the [same wire order](consent_paths.py). To find masks, restrict
positive final scores to a trial ball in the linear program for
[joint consent](JOINT_CONSENT.md) and clear denominators.
Only integer checks enter the result. Failure to find a proof
leaves the case unresolved.

Check the ordinary channels separately. Use the directed
[contact and corner distances](order_rate.py). One step
includes each earlier contact that can feed a later one in the
same write, any shared corner, or a previous neighbour report.
A change in a local contrast can affect the load, transported
hand and flux along the ordered contacts. At the opening the
links are the local turns. The [loop and closing readings](law.py)
can also depend on links around a shared corner. Two steps cover
these possibilities. Require distance greater than two from B
to A and from A to B. The spare check requires greater than
three. Compare the first complete labels, with their earlier
opening commitments. A later choice cannot affect an earlier
record on the same home.

## Controls

Reverse one recorded odd split and hold all other winners fixed.
There are 717 such first-write reversals. In 15,565 combinations
of reversal and listener at least one incoming word changes.
In 527 the listener is more than two ordinary steps from **both**
ends. On L2-7093, reversing seam 416 advances speaker 242's
first report of a double to listener 243 from index 6 to 5.
All final decisions agree. These are calculated alternatives on
the booked openings. Only the original branch was recorded.

For comparison with the [central return test](JOINT_CONSENT.md),
keep the spare step. Search pairs of listeners in address order
using both directions on the fixed exterior. The first pair
covering every opening on all four spheres is 32 and 224.
Use 32 when both work. With 0 alone, checking only the incoming
direction from the opening home leaves 423 of the 426 signs.
Their largest absolute principal phase exceeds 0.394 radians
at the stated one-sided level. Requiring every exterior leaves
124 signs with 0 and 575 allowing any witness. The corresponding
lower bounds are 0.314 and 0.381. These phase tests use the
[calibrated analyser and grid](JOINT_CONSENT.md). The duration
inference with a central return needs the chosen listener to
lie on the central geodesic of its chart. The next test drops
that requirement.

## A recorded bit that every active hand misses

On each opening seam take the sign of the sum of its two
meter readings. The 1,920 seams give 932 positive results
and no ties. Homes 32 and 224 recover all the same signs
from the delivered packets. The hash for this check takes one
byte per sign in seam order, one for positive and zero for
negative.

Exchange the readings and reverse both signs,
\((l,h)\mapsto(-h,-l)\). The sum changes sign. The difference
and comparison winner agree exactly. Under the opening
zero-mean independent Gaussian model the two alternatives
have equal weight conditional on the difference and absolute
sum. This uses the noise law, with no inference about the
hidden seed. The two opening entries are actual meter records.
The reversal is a calculation.

The difference alone enters the first turns. All loads,
incoming consent words, loop predictions and hand probabilities
therefore agree. The field update takes the same inputs.
Induction gives the same future detector law, holding later
innovations fixed. The meter entries themselves and the
commitments containing them can differ. The
[commitment check](test_pair_duration.py) reverses each pair
separately. Exactly the two endpoint roots change at label
one. Later roots can relay the difference. Final delivery
gives the raw entries themselves.

This bit is a control for a silent detector. In the
[eight proposed placements](RIM_GROWTH.md), every pair
admits a prompt one-way path in less than 0.07483 chart
time units. One period provides at least 3.00454. If a
receiver were guaranteed to record the bit on arrival
before its first commitment, a launch at the common start
in those examples would leave more than 2.9297 units to
spare. For a nonendpoint with no first record of the bit,
launch delay plus excess travel, processing and waiting
would have to consume that margin, or the channel would
have to be absent. The native meters supply no such prompt
service. Treating every silent detector as a distance
measurement would fail this control.

## A common reception bounds two moving clocks

Use a pair A and B of first sign origins passing both directions.
Each span runs from the opening to label one on the origin.
A hand may be read elsewhere at the end. Assume that each span
has both endpoints spacelike to the other home's label one.
Assume the two completed records reach one common later event
by causal paths. Receiver 0 gets both home packets after
settlement. The causal interpretation of that delivery and
especially the spacelike interpretation of silence are physical
premises. No delivery time is assigned.

Use one expanding flat de Sitter chart for the two spans and the
reception. Write m for remaining conformal distance and x for
position, with metric \(R^2(-dm^2+|dx|^2)/m^2\) and light speed
one. Put A's last event at \(m=1,x=0\) by translation and common
rescaling. Along B set \(r=|x|,\ U=m+r,\ V=m-r\). Both U and V
are nonincreasing on a future causal path. Spacelike separation
at the two ends gives \(U>1,\ V<1\) throughout. The sum \(U+V\)
is positive, even if V is negative.

For dimensionless proper duration D on B, set
\(p=D',\ a=-U',\ b=-V'\) along a smooth piece. Angular motion
can only reduce \(p^2\), so \((p(U+V))^2\le4ab\).
Use the [moving hand potential](MOVING_HAND.md) on this wider
domain. Direct differentiation gives

\[
 z=\frac{U+2-V}{U+V}=\frac{1+r}{m}>1,\qquad
 \frac{d}{ds}\operatorname{arcosh}z
 =\frac{a(1-V)+b(U+1)}{(U+V)\sqrt{(1-V)(U+1)}}\ge p .
\]

The inequality is the arithmetic and geometric mean bound.
Integrate over the pieces. At B's last event let m equal
\(m_B/m_A\) in terms of the two unscaled end coordinates.
A common reception at remaining distance \(w>0\) in scaled
units requires \(r\le1+m-2w<1+m\) by the triangle inequality.
Thus \(\cosh D_B<1+2m_A/m_B\). Exchange the two homes and
multiply, using \(\cosh D-1=2\sinh^2(D/2)\). The result is

\[
                 \sinh(D_A/2)\sinh(D_B/2)<1 .
\]

There is no bound on one duration alone from this product.
It uses neither a common start nor a stationary receiver.
The argument above extends the geometric estimate by hand.
The Lean result about relay messages concerns only the discrete
reading.

## Compare the signs without choosing a faster home

With [direct modular matching](MODULAR_CLOCK.md) the proposed
duration for an unwrapped absolute phase x is \(2\pi x/\ln3\).
Principal magnitudes are no larger. Join two signs by an edge
when their origins qualify. If the largest principal magnitude
is x at B, the bound at each adjacent home is

\[
 h(x)=k^{-1}\operatorname{arsinh}(1/\sinh(kx)),\qquad
 k=\pi/\ln3 .
\]

If \(x\le c=\operatorname{arcosh}(3)/(2k)\), allow c everywhere.
Otherwise cover the range from c to the frozen level 1 forecast
\(\theta=0.52534410485\) in steps of at most 0.001 radians,
then include the whole interval from \(\theta\) to \(\pi\).
For a possible maximum at B in \([l,u]\), allow \(h(l)\) at
each neighbour and u elsewhere, including B. This covers ties.
Unused pair constraints can only weaken the test.

For each assignment use the [projected forecast score](JOINT_CONSENT.md)
with both senses of rotation and the same numerical allowances.
Condition on the record settings. The proposed phases must be
fixed before the independent sign draws. For the true assignment
the product of the factors has expectation at most one. Taking
the **minimum** over assignments after seeing the signs cannot
raise that bound. Use a separate minimum per settlement. Multiply
across the four independent sign samples. Each sign enters once
irrespective of how many edges touch it.

| Comparison | Pairs | Log of product |
|---|---:|---:|
| Final consent decision alone, ordinary distance above two | 38,220 | 5.007 |
| All incoming words, fixed exterior, above two | 34,264 | 4.808 |
| Same with another 0.01 allowed in each probability | 34,264 | 2.759 |
| All incoming words, fixed exterior, above three | 28,161 | 0.902 |
| All incoming words, every exterior, above two | 5,634 | −3.941 |

For the fixed exterior above two the four contributions in
booking order are 1.476, 0.500, −0.039 and 2.871. The 5% cutoff
for each fixed comparison is \(\ln20=2.996\). These analyses
reuse studied data. The cutoff has no correction for selecting
readers or comparisons across the research programme.

The [moving and stationary placements](RIM_GROWTH.md) permit
waiting. A missing response can mean a receiver waits or has no
suitable signal. Determining which explanation applies needs an
independent bound on the delay from release through detection.
The sign comparison alone establishes no proper-time standard.

## Replay

~~~sh
p=model.candidate_laws.unison_loom
python -B -m "$p.pair_duration"
python -B -m pytest -q model/candidate_laws/unison_loom/test_pair_duration.py
~~~

The manifest with LF endings has SHA-256
`e3258697510fb6aa50601e39b25d72e198b694b72623e49ffa0cb7fb54b80902`.
The result hashes use bytes in listener then origin order for
the two relay tests before imposing ordinary distances. The
witness hash uses one address byte per origin in order.
