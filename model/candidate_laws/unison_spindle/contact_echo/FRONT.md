# Can these pulses travel straight between fixed stations?

**The first electric changes rule out one direct travel model
in every Euclidean dimension.** Four contacts suffice. Each
station can have its own constant clock rate, time origin and
transmitter and receiver delays. The test assumes a first
arrival changes the next close. It uses paired observations
with the same detector draws.

**A second result survives fresh detector errors.** On a
contact with unchanged transactions the response to two
remote pulses differs from the sum of their separate effects.
The comparison needs no spatial metric.

[Plan](FRONT_PLAN.md) · [Reader](front.py) · [Measurements](front.json)
· [Distance test](front_length.py) · [Proof](Front.lean)
· [Controls](test_front.py) · [Matching locations](AGREEMENT.md)

## 1 · What is a pulse?

Use the standalone [Collider](https://github.com/muellerberndt/large-defect-collider/tree/5e1371f8276a9b01989c3dbc855c178da660f31d)
on the [same booking](CROSSED.md), L2-4286093, with Unison
Spindle and the matching Loom control. The final law remains open.
The label of each origin's first report is zero. A contact number
is its position in the appointment order for this preparation.

At report 1 exchange the two input draws at one of ten contacts.
The comparison changes the two transfers on this contact by
opposite units at reports 1 and 2. Each home keeps its difference
until the second visit. No other transfer changes anywhere.
All runs settle at 91 reports. Both service orders agree and
the original preparation reproduces the earlier files.
Verify the records at 0 and 319 on both laws. Count their
common electric and loop measurements once.

### Two separated pulses

Use 68 between homes 229 and 237 and 99 between 77 and 79.
For each source separately the set of homes with changed
transaction words is disjoint from the other set. With both
pulses the word sequence at every home equals the corresponding
single-source sequence or the original. This holds through
settlement. Homes 42 and 45 on contact 54 see unchanged words
in all four cases. That contact is halfway along one shortest
chain of corner comparisons.

## 2a · What changes at the midpoint?

Use only the close on 54 and the four loop channels on each of
its two corners. For either instrument form the sequence

\[
 D=Y_{\rm both}-Y_{68}-Y_{99}+Y_{\rm neither}.
\]

Any sum of separate responses to the two settings gives zero
in the conditional mean. This covers a linear response to the
entire transfer history with arbitrary memory, changing
coefficients and common initial data. It also covers a sum
over homes of arbitrary functions of each home's own transaction
history. A joint source, nonlinear propagation, a different
readout or a clock that depends on both settings could change
the prediction.

Use the controlled paired readings for a direction D. Then
take 16 complete repetitions per setting on each law with
fresh loop and closing errors. They never steer a transfer on
this preparation. Verify the input streams independently in the
[detector audit](identify.py). Form the same contrast of the
fresh means. With independent Gaussian errors of variance three,
the variance per component is 12/16. Project on the paired
direction after the six early reports. An additive response
has zero projection. A gain of one gives the paired prediction.

| Reader | Projection in standard errors | 99.9% gain interval, rounded out | Early control, upper tail |
|---|---:|---:|---:|
| Electric | 6.90 | [0.615, 1.739] | 0.322 |
| Loop | 29.07 | [0.858, 1.078] | 0.387 |

The early test uses the squared norm on 6 electric and 48 loop
readings respectively. These are four preselected tests with
error allowance 0.001 each. The two instruments resolve an
interaction on the same preparation. The comparison gives
no unique mechanism for it.

## 2a · When can another contact respond?

Join two contacts if they share a corner ring. The source
close can change immediately at report 1. The next force uses
the updated links around each ring. In one further report
an electric difference can reach only contacts sharing a ring
with an affected link. This follows by induction from the
[actual update](../../unison_loom/connection.py). The sole
subsequent change of transfer is at the same source. Thus a
contact d moves away cannot see a changed close before report
\(1+d\) when the same detector errors are used. Cancellation
could delay it.

The measured first change is at that bound for **4,800 of
4,800 comparisons**. This includes the ten source closes.
At a numerical threshold of \(10^{-12}\), 4,795 differences
still clear the threshold at that first opportunity. The
smallest of the 100 comparisons among the ten stations is
above \(4.73\times10^{-12}\). These are paired differences
in the executable's arithmetic. Inferring the first response
from separately noisy instruments is a different experiment.

## 2b · Can independent clocks rescue straight travel?

Take A, B, C and D at contacts 32, 257, 259 and 420. The
first changed close at j following a pulse at i has this
delay r, measured in reports from the launch label.

| From and to | A | B | C | D |
|---|---:|---:|---:|---:|
| A | 0 | 9 | 4 | 5 |
| B | 9 | 0 | 7 | 5 |
| C | 4 | 7 | 0 | 9 |
| D | 5 | 5 | 9 | 0 |

**Hypothesis.** Let each station have its own positive period
\(t_i\) and its own origin \(o_i\) at the report 1 marker.
Allow a fixed nonnegative delay to launch from that marker
and another before registering a signal. Put \(u_i=o_i+\)
launch delay and \(v_i=-o_i+\) receiving delay. Thus
\(u_i+v_i\ge0\). Divide putative Euclidean distances by the
common positive speed and call the results \(d_{ij}\).
If the first effect appears at the first receiving close
that can register the arrival then, allowing both endpoints,

\[
 (r_{ij}-1)t_j \le d_{ij}+u_i+v_j \le r_{ij}t_j
 \qquad (i\ne j).
\]

These are conditions on a proposed comparison of the clocks.
No clock was synchronized to a simulator step.

### Four stations suffice

The [design](FRONT_PLAN.md) called for a common rate and
extra contacts to bound the delays. After reading the records
we found the stronger check below. It uses only these four
stations and allows all four rates to vary independently.

Write \(p=d_{AB}, q=d_{CD}\) and \(p+q=16s\).
The sum must be positive. If both distances vanished, the
lower bound on A to B and upper bound on C to B would give
\(u_A>u_C\). The bounds on C to D and A to D give the reverse.

For the four sides \(x,y,z,w\) in order AC, AD, BC, BD,
the timing inequalities and triangle inequalities imply

\[
 20s\le10x\le53s,\quad 35s\le10y\le66s,\quad
 40s\le10z\le82s,\quad 22s\le10w\le62s,
\]
\[
 73x+101y+122z+84w\le2071s.
\]

To verify these nine linear implications, take one row of
[integer weights](front_weights.txt) per bound. Divide the
remaining entries by the first. Apply the resulting nonnegative
weights to the four delay sums, the lower and upper slacks
for each directed pair in lexicographic order, and the twelve
triangle slacks in lexicographic order of triples with first
index smaller than last. The [checker](front_length.py) verifies
each coefficient exactly, allowing a stronger bound on s.
Linear programming found the weights. No optimizer is needed
to verify them.

Expand \((10x-20s)(53s-10x)\ge0\) and the other three products.
Sum and use the linear bound. The sum of squared sides is at
most \(126.96s^2\). The sum of squared diagonals is at least
\((p+q)^2/2=128s^2\). In Euclidean space, sides squared
minus diagonals squared sum to \(\|A+B-C-D\|^2\), which is
nonnegative. [Lean](Front.lean) checks the coordinate identity
and the contradiction from the nine bounds.

**A compatible alternative.** On a circle of circumference
18.7 put A, B, C, D at 0, 9.8, 3.6, 14.2. The shorter arcs
at unit speed and period, rounded up, reproduce every entry
of this four-station table. The full corner route predicts
all 4,800 measurements. The table therefore cannot establish
a dimension, much less a gravitational source. The exclusion
assumes fixed stations, direct paths, a common speed and the
specified readout. An earlier invisible signal, variable rates
or different delays on different routes remain possible.

## Replay

Set LDC to a clean checkout at the linked revision. The first
command runs both laws, writes the replays and checks the
deliveries. Omit the generation options for an existing archive.
The second command checks the fresh detector draws as well as
the electric address measurement.

~~~sh
p=model.candidate_laws.unison_spindle.contact_echo
python -B -m "$p.front" temp/front --generate "$LDC" --workers 4
python -B -m "$p.identify" temp/front
python -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison_spindle/contact_echo/test_front.py
lean model/candidate_laws/unison_spindle/contact_echo/Front.lean
~~~
