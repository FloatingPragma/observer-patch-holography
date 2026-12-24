# Can a compensated transfer be read across the sphere?

**2a · Observer measurements.** Homes 0 and 319 share the settled
Unison Spindle records. Can either recover a withheld comparison
sign from distant ring and electric meters after both loads have
returned to the same values? Does the answer survive taking only
the difference of reflected readings? The final law has not been
found.

## 1 · Substrate and design

Use [the Collider and delivery checks](DESIGN.md) on 96 new
Level 2 preparations, 1538093 through 1633093 in steps of 1000.
Include every start, pair with Loom and count their common field
only once. The first 64 starts of [the surface study](results.json)
informed the detector, distances and horizon. They contribute no
confirmatory trials.

Use the first [compensated choice](../../unison_loom/LATE_SIGNAL.md)
in the existing induced matching order with a reflection that
fixes **both** reporting homes and exchanges the two incident
corners. Require both stop flags unchanged on reversal. If this
fails, abstain on the entire start. Verify both orders of the
two repairs and repeat selection under the opposite answer.
Retain the sign separately. Erase its two opposite offsets in
the transfer ledger. Disclose the initial opening differences.
All branches use the same actual remaining transfers. The two
calculated alternatives are predictions. The only answers come
from the actual delivered meters.

## 2a · Fixed comparisons

Let lag 1 be the report immediately after the choice. Use every
available lag 2 through 48. A corner's distance is the minimum
number of corner adjacencies to either incident corner, and a
seam takes the smaller of its two distances. Use the far region
at distance at least seven. These counts specify detector
addresses and order. No speed or elapsed time is supplied.

Predict the four ring channels at each opening and the central
electric reading from the previous close and current opening,
averaged equally. In each branch step the [field equation](../../unison_loom/connection.py)
from the initial contrasts and transfer ledger. For each meter
take half the sum and half the difference under reflection.
Reverse the imaginary ring channels for a reversed traversal
and the electric sign for a reversed seam. Keep each projection
separate. For each prediction let B be the midpoint of the two
branches and D half of branch one minus branch zero. Predict
one for a positive sum of D times the reading minus B, zero for
a negative sum. A zero score abstains. Use the full inner
product on the projected data including both sides of each pair.

Test the four far comparisons, both projections on both meters.
Also test the two far difference projections with a second
predictor whose disclosed transfers **end at the return**.
Continue with zero drive, computing the full horizon before
matching the available reports. On both meters check a control
at far lags 1 through 7 using the full ledger difference
templates for lags 31 through 37, restricted to available pairs.
Also retain distance 1 through 3 as a positive control on the
two full ledger differences. Use one directional exact fair
sign test per comparison at 0.001 each, covering ten comparisons
at 1% by the union bound. Preserve sign errors, abstentions,
short histories and starts without a choice. A passing early
control calls the attribution into question.

## 2b · What the test can decide

The null for each difference is that changing just this choice
cannot change the distribution of the reflected difference
conditional on the disclosed settings. This includes an additive
response to the signed pulse that respects the reflection,
with arbitrary radial memory, amplitude and common clock, on
top of any sign-independent background. A sign-dependent change
in the asymmetric medium or apparatus can violate this null.
The test does not exclude spatial isotropy in distribution over
preparations. It cannot alone identify a depth, a particle, a
proper clock or a gravitational source.

## Why the hidden sign is fair

At a given contact the two opening readings have the same
electric mean. Their independent Gaussian errors have equal
variance. The difference is independent of the average. Its
sign is fair even at a specified magnitude. The first opening
also initializes the field, so the [selector](mirror.py) only
uses choices at subsequent openings.

Reverse the allocation at the first qualifying contact. At
each of its two homes the two intervening repairs have the
same gains in both cases. Every other home therefore sees
the same changes of load. At the second visit the total is
unchanged and the next comparison has the same winner. All
loads rejoin. The two gains at the source differ by +1 and
−1 in chronological order between branch one and branch zero.
The matching uses only the incoming loads. Its contacts have
no neighbouring endpoints. Earlier candidates in the block
therefore have the same eligibility. The stop check keeps
both visits available in both branches. Repeating the selection
and checking both legal orders is part of [every trial](reflections.py).

The later opening means can change. Keeping the same opening
errors preserves every later comparator sign. No hand sign,
field reading or final digest selects a launch. Thus the two
ledger entries with the offsets removed, the initial differences
and the available report count are invariant under reversal.
This is the sign symmetry of the random law. The fixed seeds
implement a reproducible sample of that law.

Let $P$ denote the signed permutation of a meter under the
reflection. The two projections are $(I+P)/2$ and $(I-P)/2$.
The [geometry check](test_mirror.py) verifies the involution
and that the loop impulse transforms as the electric meter.
For a projected response independent of the sign conditional
on the disclosed settings, every nonzero decision is right
with probability one half. Conditioning on the decisions
including their abstentions therefore gives the binomial tail
over independent preparations. A correct template amplitude
is unnecessary. Both detectors see the same launches, so do
not combine their probabilities as independent trials.

## What is too early?

At lag one the two calculations can differ only on the source
seam and its incident rings. Suppose both corners of every
changed seam have distance at most $j-1$ after $j$ steps.
Each changed loop then has distance at most $j-1$. The next
force can change a seam only if it touches such a loop. The
other end is then at distance at most $j$. The only remaining
transfer difference is on the original seam at the return.
This proves the bound by induction. Independent meter errors
carry no further information. The scorer also checks equality
of the calculated readings ahead of this bound on each trial.

The argument concerns the field channels with compensated
transfers. It gives no bound on when a receiver learns an
archived sign from another home by ordinary delivery.

A sharper control removes the loop force from the electric
update while keeping the same contacts and transfers. In that
calculation the two electric histories rejoin on the second
transfer. Only the original seam link can then retain a
difference. No ring outside the incident pair can distinguish
the choices. This control is an implication of the modified
equation. Both executed laws retain the force.

## What the two receivers recovered

The [96 paired starts](reflections.json) all supplied a choice.
There are 120 eligible reflections among 480 contacts. Each entry
in the table gives correct, wrong and abstaining starts, in that
order. A missing interval and a zero contrast both abstain.

| Records shown | Ring | Electric |
| --- | --- | --- |
| Far sum | 75 / 18 / 3 | 75 / 17 / 4 |
| Far difference | 81 / 12 / 3 | 78 / 14 / 4 |
| Far difference with transfers only through return | 46 / 47 / 3 | 43 / 49 / 4 |
| Early far difference with later templates | 32 / 38 / 26 | 27 / 43 / 26 |
| Near difference | 89 / 7 / 0 | 90 / 6 / 0 |

With the later transfers disclosed both far differences pass.
Their respective one-sided tails are $4.92\times 10^{-14}$ and
$3.09\times 10^{-12}$ or smaller. The sums and near controls
also pass. Neither early control passes. The transfer cutoff
leaves both meters at chance under the stated test.

For example, on L2-1538093 at report 10 the comparison on
seam 425 favoured the lower address. Both far differences
recover this choice. Both early controls miss. The
[sign table](reflections.json) gives the report and seam for
every choice. It lists decisions in the order of the table
above, with zero for abstention.

A response carried only by adding a reflection-symmetric wave
to a fixed asymmetric background cannot explain the far
differences under this test. Any number of radial layers
preserving that symmetry would have the same problem.
Coupling the pulse to an asymmetric background can account
for the result on the surface. The two meters resolve a
conditional response. Their performance with a zero future
drive gives no evidence that the launch alone predicts the
distant answer. An observer testing depth still needs an
independent path comparison. See the [timing check](OFFSET.md)
on the same instruments.
