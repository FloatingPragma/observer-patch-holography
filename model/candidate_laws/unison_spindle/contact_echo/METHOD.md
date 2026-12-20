# A return on the transfer record

## 1 · What comes back?

Homes 0 and 319 receive the active journals after settlement.
The origin labels let them match local contacts, transactions, electric
readings and hand signs. Count both copies once. The two laws use the
same load comparisons and field readings. The hands differ.

### Two departures can lead to the same arrival

On the archived L2-7093 history use contact 458 between homes 124
and 127. Its two positive comparisons at local reports 0 and 3 give
the extra unit to 124. Reports here start at zero. Home 127 can ask
which of these decisions mattered for the later vacancy at home 186.

| Comparison at 0 | At 3 | Sum entering 3 | Load at 186 after 11 | Load at 127 after 16 |
|---|---|---:|---:|---:|
| − | − | 0 | 1 | 1 |
| − | + | 0 | 1 | 1 |
| + | − | 1 | 1 | 1 |
| + | + | 1 | 0 | 0 |

Only the last row is a measurement. For the other rows
[change the indicated winners](shared_arrival.py) and keep all
other comparator choices. Both legal service orders give the same lists.
All four calculations preserve the stopping record and rejoin the
original loads by close 17.

**A decision at 186 also matters for the return.** Hold both
earlier choices positive and reverse contact 120 between 186
and 257 at report 12. The incoming sum there is one. Switching
the winner removes the vacancy at 127 after 16. The unit
difference reaches 127 through 257, 259, 258, 121 and 126.
In each of the other three rows the incoming sum at contact
120 is two. Switching the winner has no effect on that allocation.
All eight transfer lists rejoin by close 23. Thus on this fixed
background the vacancy at 186 requires both early positive choices.
The vacancy back at 127 requires **all three**. The mixed response
concerns the integer transfers. Other electric and hand responses
to changing a port comparison can persist after the loads rejoin.

The first decision controls whether the second has an extra unit
to distribute. Changing either one alone makes the vacancy disappear
at both stations. The two differences leave 127 for 126 at reports 1
and 4. Both reach 186 from 257 at the very same contact at 11.
They share the onward path from there, including release at 12 and
return to 127 at 16. A reader assigning the two departures strictly
increasing times cannot give both the same outward travel time.
Changing the clock origins preserves the contradiction.
[Finite implications](ContactEcho.lean) · [Independent check](audit.py)

This example concerns conditional responses. A second operation
at the same contact can depend on the first. Calling every such
response an independent prompt signal would misidentify a joint
decision. The effect leaves open faster signals and paths with
different delays.

Use the [Spindle manifest](../manifest.json), SHA-256
`ef85f323a14f79bf09aba688bdedbb84afb9e25c174f05976971be1a47210767`,
and the [Loom manifest](../../unison_loom/manifest.json), SHA-256
`e3258697510fb6aa50601e39b25d72e198b694b72623e49ffa0cb7fb54b80902`.
The two determinations share the same electric records.

### How to follow a difference

An even incoming sum splits equally. With odd sum the winner gets
the extra unit. On reversing one odd decision the two outputs change
by opposite units. At any later contact with a single changed input,
both rounded halves are nondecreasing in the total and their sum
changes by one. Exactly one output therefore carries the unit. When
opposite units meet, the sum is unchanged and both disappear.
[One-contact proof](ContactEcho.lean) · [Reader](routes.py)

Follow the difference leaving A to the first re-entry. Require an
absent close at A and a full close at B between the departure and
the return. B lies at least three contact steps from A. The other
unit must avoid both stations. Follow both assignments through
recombination. Require the complete stopping record, including every
intermediate decision, to agree. The comparison uses the later
transactions. It identifies no tagged object.

## 2a · What the two receivers can measure

### Before opening the later reports

From the first incoming loads subtract one at each home to give
\(x\). The forecast uses these numbers and each home's three
appointments in local order. A pair with total \(s\) gives each
end mean \(s/2\), since the comparison of the two openings is
fair conditional on the past. One report therefore acts on the
mean by a product \(P\) of pair averages. Disjoint pairs commute.
Use \(P^k x\) for the forecast at close number \(k\) counting
the first close as number one. Only the [forecast](opening.py)
uses averages. The Collider executes every allocation.

Compare two readings. The transaction words give the actual closing
loads less one. For the second reading add to \(x\) the outward
electric sums on that close. The [balance law](../../unison_loom/BALANCE.md)
cancels the loop contributions. The calibration gives independent
Gaussian errors of variance three on the individual edge readings.
The two tests share the same transfers.

Expanding the product of averages assigns weights to paths of
influence. At each contact half stays and half crosses. In \(k\)
reports the weight that never leaves its home is \(8^{-k}\).
The diagonal of \(P^k\) in excess of this gives the return term.
To isolate the part that reached a second neighbour, remove a path
at its first exit from the one-contact neighbourhood of its own
origin. Subtract the surviving diagonal from the full diagonal.
The distant contribution uses all entries at least three contacts
from their origins. Reversing the appointments gives the transpose
and preserves the diagonal exactly.

For each change let \(w\) be the original forecast minus its rival.
Measure \(w^\top Y\) on the closing readings \(Y\). The strength is
one plus the measured residual from the original forecast divided
by \(\|w\|^2\), summing numerators and denominators across starts.
The rival sets this strength to zero. This tests each direction
with the remaining response fixed. Other maps with the same
projected mean are tied.

To see the error bound, move the weights backwards through the
contacts. An odd split against weights \(a,b\) gives an innovation
\(\pm(a-b)/2\). An even split contributes zero. The variance proxy
\((a-b)^2/4\) is half the decrease of squared norm under the
backward average. Adding gives
\[
 V=\tfrac12\big(\|w\|^2-\|(P^k)^\top w\|^2\big).
\]
At a stop \(t<k\), read the final actual close with weights
\(v=(P^{k-t})^\top w\). This ends the innovation sum early.
Its conditional exponential bound remains valid with the same
budget. For the electric score add the maximum of
\(3\|D^\top v\|^2\) over possible final reports, with \(D\)
the outward sum. The two-sided allowance on the pooled sum is
\(\sqrt{2\sum V\log(2/\alpha)}\). Any tested rival must share
this noise bound about its own stated mean.

### A second reading on the selected trips

The [selection](PANEL.md) depends on the opening differences.
For the electric test choose one gate per settlement. Require the
entire choice to survive reversal, with only the sign of the
difference changed. Thus the retained assignments form disjoint
pairs of equal probability under the fair comparisons. The
stopping test ensures that each pair uses the same list of
available comparisons.

Average the electric close and next mean opening on each of
the three incident edges. Subtract the midpoint of the two
predicted outward sums. Orient the result toward the observed
branch. Under the calibration each affected close gives mean
\(1/2\) and variance \(9/2\). The opening sum and difference
are independent. Compare the gain to one with the two-sided
normal interval. The preceding unaffected close checks for
an earlier contrast.

Under a sharp null of unchanged meter readings, condition on the
unordered pairs. Each per-start sum \(s_i\) changes sign with
the assignment. For \(Z=\sum s_i/\sqrt{\sum s_i^2}\), the upper
tail at positive \(z\) is bounded by \(\exp(-z^2/2)\) using
the exponential moment of independent fair signs. Take both
tails for the earlier control. [Electric reader](meters.py)

### Which turns reach the analyser?

For the [hand comparison](timing.py), add pairs at disjoint
stations. A moved hand always fires on its final report.
Every free turn since its reset therefore occurred at the
opening address. A sign may be read elsewhere. Mark only turns
after departure through return at A and after reception through
release at B. Trace them to their actual sign. Keep a count of
turns with no active answer through report number 48. A separate
test uses only signs whose full interval lies inside the marks.

The [reader](../clock.py) keeps a polynomial in the marked
triplet phase and a count for the marked doublet phase. On
unmarked turns it applies both native rotations directly. The
[direct calculation](../registration/replay.py) uses the opposite
end of each transaction, an independent pulse calculation and
the other legal service order. For the deferred alternative,
apply all marked turns together at the last opening before the
sign. Loom's free doublet phase commutes with every intervening
operation. Deferral there gives identical probabilities.

Predict each sign using the constant angles [learned on separate
unit-load arrivals](../registration/BLIND.md). Against any fixed
competitor the product of likelihood ratios has expectation at most
one under that competitor, conditional on the settings. This uses
the independent sign draws and resets. Reject above \(1/\alpha\).
The [rate comparison](rates.py) bounds the likelihood across
closed intervals using the [frequency expansion](../registration/crossing.py)
and a second bound from concavity of the logarithm. If the amplitude
is \(\sum c_j e^{-i r f_j}\), set \(m_k=\sum |c_j||f_j|^k\).
The absolute curvature of either sign probability is at most
\(2(m_1^2+m_0m_2)\). Apply the log tangent to the resulting
quadratic upper bound and maximize over each interval. Near a zero,
bound the probability first and then take its logarithm.

### Do the two stations have to respond on the same trip?

Separate totals could come from disjoint sets of trips. For each
station take the event that the trained prediction beats the
stopped prediction in likelihood. [Enumerate](joint.py) the
possible sign words to get its stopped probability \(q\).
Subtract \(q\) from the event indicator to give \(Z\).
If either station follows its stopped law conditional on the
other station's answers, \(1+\lambda Z_A Z_B\) has expectation
one. Choose the nonnegative stake using only the two forecast
laws, keeping every possible factor positive. Divide by
\(1+\lambda\,10^{-6}\) to allow a probability error of
\(10^{-7}\) on each of up to ten signs. A missing side contributes
one. The same argument applies to deferral.

Multiply across disjoint sign sets under the conditional product
law. With up to \(k\) exceptional pairs, dropping the \(k\) largest
positive log factors leaves at most the sum on the nonexceptional
pairs. Inverting this one-sided test gives a lower bound on the
number of exceptions. The bound identifies no particular pair.

## 2b · From common events to a travel bound

Suppose A and B have rates calibrated in a common unit and unknown
constant clock origins. Suppose the selected closes mark the physical
departures and receptions. Let \(a\) be the interval on A from departure
to return, and \(b\) that on B from reception to release. Subtraction
cancels the two origins. It gives the sum of the legs, even for
different travel durations. If both legs take at least \(D\),
then \(2D\le a-b\). Conversely, any nonnegative \(D\) satisfying
this inequality fits some relative offset, by taking the outbound
leg to last \(D\). [Both directions](ContactEcho.lean)

This is a single comparison. A common offset across repeated trips
could supply more constraints. Errors of at most \(\epsilon_A\) and
\(\epsilon_B\) per event on the two clocks increase the upper bound
on \(D\) by \(\epsilon_A+\epsilon_B\). Each event's timing inside
its local report would need calibration. The signs test rates across
preparations. They give no separate rate estimate for every home.

A distance also needs a measured propagation speed, a rule for the
path and a delay bound at both ends. The two-input example excludes
identifying all these responses with equal prompt transits. The
readings leave open the depth, expansion and gravity of an effective
geometry. Neither a conserved load nor the unit change of a comparison
identifies a particle.
