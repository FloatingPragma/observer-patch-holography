# Can the sender distinguish a reply before its transfers change?

Use an independent panel for a second question about the
[contact experiment](README.md). The earlier 768 pairs, in
particular the first 60 on Spindle, are development data here.

## Booking

Run all 768 Level 2 seeds 4194093 through 4961093 in steps of
1,000 on each of Spindle and Loom. Use the complete standalone
Collider at `5e1371f8276a9b01989c3dbc855c178da660f31d`.
Settle and verify every run. Compare deliveries at homes 0 and
319 and keep both manifest digests per part. Count shared
electric and loop readings once. Fix the readers and the error
budget before inspecting this panel's outcomes.

## 1 · Substrate

An odd choice at A can change a later load at B. At B's first
appointment after that close the total is odd for one launch and
even for the other. The second choice can then affect the
returned load at A only on the odd branch. Look for an exact
four-way table of this form. Require the same question under
all four assignments. Check schedules and termination. Count
one measured record per start. Retain the reasons for exclusion.

## 2a · Observer measurements

Use the later comparison settings for a conditional test.
Withhold both assignments when constructing the four predictions.
Ask whether the electric and loop readings incident on A distinguish
B's changed allocation before **any** of A's transaction words
would change under that decision. Test later readings separately.
Keep an earlier control, the even branch and an additive alternative.
Test whether delaying the predicted response preserves the readings.
Use the two hands as separate instruments on these same records.

## 2b · Emergent consensus universe

Compare the four events on each pair of histories. A field
response earlier than the first changed local transaction
would invalidate using that transaction as the first sign of
the reply. State which other routes and detector delays remain
possible. Neither the order of the comparisons nor a successful
decoder sets a unit of proper time.

## Fixed comparisons

### Four assignments of the same question

Label reports from zero. On report 1, 3, 7 or 11, reverse one
odd allocation. Trace the unit differences by [the two outgoing
wires](METHOD.md#how-to-follow-a-difference). Use A for one
starting address. The unit leaves A. It later has a first
close at B, at least three contact steps from A. At the first
appointment of B's next report the total differs by one.
Require the corners of A to be disjoint from both homes of
the B decision and conversely.

Call the launch that makes this total odd \(x=1\). On that
branch change the relay winner. Require a first closing
difference at A strictly after the relay decision. Call the
choice that produces the return \(y=1\). Relative to the
inactive branch, the change must be \(sx\) at B on reception
and \(sxy\) at A on return, with the same unit \(s=\pm1\).
Allow no earlier closing difference at B before reception
or at A from departure through the close before return.

Use the [selection algorithm](relay.py). Follow both changes
through reunion within 32 further reports from launch.
Find the first local word at A that differs between 10 and
11, including a change confined to the other input. Maximize
the number of reports from the relay decision to this first
word, then the contact distance. Break remaining ties by the
order of enumeration. Check the entire choice under all four
assignments. Drop a changed choice without substitution.
Check all four transfer lists in both service orders and keep
every stop flag unchanged.

Conditional on the remaining comparisons, the two assignment
bits are fair and independent on a retained set of four.
Indeed, one assignment passing implies that each member of
its set selects the same question, the same canonical labels
and the same four lists. The matching stop flags make the
available length identical. The comparisons use the differences
of the opening readings. Their means and the closing and
loop errors are independent of these differences under the
calibrated Gaussian detector law. Only the observed member
contributes a reading.

### Read A's three contacts and three corners

The [reader](relay_signals.py) uses the opening contrasts of
report zero to initialize the measured field model. Later
choices enter the field prediction only through their transfer
lists. Thus 00 and 01 give a single prediction \(R\).
The activated predictions are \(C-D\) and \(C+D\) for 10
and 11. Keep both choices hidden when building the templates.
An independent calculation uses the other transaction endpoint
and the native link update. This is a calculation conditional
on disclosed settings. The receiver has the records after
settlement.

Take the four loop channels on each of A's three corners
and the three electric contact readings separately. Begin
at the relay report. First cut just before A's first changed
word. Separately keep through 24 reports counting from the
return, or settlement if earlier. Average the close and the
next opening mean on each contact. Use the close alone on
the last report before release, before the first changed word
and at the end of the record used. Thus every reading precedes
its cut. Divide by the noise standard deviation, \(\sqrt3\)
for a loop or single close and \(\sqrt{1.5}\) for the combined
electric reading.

Let \(a=2x-1\), \(b=2y-1\), \(p=D^\top D\) in these units.
On a measured vector \(V\), form
\[
  S=bD^\top(V-C_x),\qquad W=a(S-p/2),\qquad C_0=R,\quad C_1=C.
\]
Use the signs of \(S\) for relay votes on each branch and
the signs of \(W\) for interaction votes. Count ties against
a positive claim. For two-sided blank checks remove zero
votes. Set directions of norm at most \(10^{-7}\) to zero
before scoring. As an early control use the last record before release,
subtract its branch prediction and project on the report with
the largest unscaled norm of \(D\) in the full record. Orient
by \(b\). No decision should be visible then.

Under a response independent of the relay choice the chance
of a correct binary vote is at most one half. Under an arbitrary
additive response to the two choices, the four \(W\) values
sum to zero at fixed common detector error. Identical additive
error distributions allow this coupling. Hence at most three
votes out of four are strictly positive. Use the corresponding
binomial upper tails over independent settlements.

**Weak interactions.** Stake \(1/(4\max(1,\sqrt p))\) on \(W\).
Clip the resulting increment to [−0.99, 0.33]. If any value
was raised at the lower end, the other three cannot add more
than 0.99. Otherwise the sum can only decrease.
[Finite proof](Relay.lean)
Add one and multiply across starts. For a lower bound on
exceptions to additivity, remove the largest positive log
factors as in the [joint clock comparison](PANEL.md#can-the-two-effects-come-from-different-trips).
Use log(2000) plus \(10^{-6}\) as threshold.

**Gain and delay.** Under the calibrated noise law, sum \(S\)
on each branch and divide by the sum of \(p\). The predictions
are zero and one. For the interaction use \(W/2\) and \(p/4\)
in their place. This estimates the coefficient of \(abD/2\)
with the forecast additive part fixed. Each sum has variance
equal to its denominator. Use two-sided normal intervals.
They test a specified calibration. The four-way bounds allow
arbitrary additive responses.

On the activated branch test an alternative signal \(D\)
delayed by one, two, three or four local reports at A. Fill
the front with zeros. Keep \(C\) fixed. Allow a new offset per
component and a common arbitrary delayed amplitude on each
start for each instrument. Project \(D\) off the offsets and
that delayed template in noise units. In the gain comparison
use this remainder in place of \(D\). The delayed model
predicts zero, the original one. This tests the timing of
the contrast with its declared reference and response shape.

### Hide the later comparisons

For a separate challenge take twelve reports starting at
release. Record short histories separately. Use the two
possible transfer lists through the release report. After
that report, hide all later comparisons, use the pair means
for the drive at every subsequent appointment and evolve
the nonlinear field prediction. This approximation gives
two templates. It need not give the true mean field.
Test the binary votes on both branches as above. The final
close stands alone and the first changed word no longer
enters the template or the weights. The initial choice of a
question still uses later records.

### Clock readings and error budget

Use [the earlier registration](PANEL.md#conditional-responses)
with one pair per retained start. Mark all openings after A's
departure close through its return close and the one opening
after B's reception through release. Use all touching signs for
the two rate covers and two deferral comparisons per law, then
the five [paired tests](PANEL.md#can-the-two-effects-come-from-different-trips).
A single turn already at readout offers no deferral contrast.
These tests condition on the transaction settings.

For each instrument and each cut, allow 0.0005 each for three
vote tests, the capped test, three gains and four delay tests.
Add two early checks and four hidden-comparison tests at the
same allowance. The fifty comparisons cost at most 0.025.
The thirteen hand comparisons at 0.0008 each bring the family
allowance to 0.0354. The bounds apply under the stated
calibrations and sampling law. Keep numerical checks separate
from the sampling allowance.

## A separate test with no predicted field values

Use A's and B's local corner readings, contact meters and
transactions on these same starts. Read the gain of the
measured loop impulse. A measured change at A before a
different local transaction could travel through this channel.
The test uses the [central electric balance](../../unison_loom/BALANCE.md)
on the Spindle records.

At A take the reports after departure through the return
close. At B take the release report. Also use A from the
release report up to but excluding its first changed word.
For a gain estimate use successive disjoint blocks of four
reports within each interval and keep any final shorter block.
Subtract the recorded contact gains from the final electric
close minus the initial opening mean. Compare this with the sum
of the measured loop forces on those same reports and,
separately, on the reports one earlier.

Use the two independent directions of the local loop force.
In each direction divide each reading by its noise standard
deviation. Write \(U\) for the electric change and \(W\) for
the loop force sum. The two errors are now independent standard
normals conditional on all comparator differences. Write \(s\)
for the ratio of loop to electric noise scales before division.
Under a gain \(g\) the means obey \(E U=gs E W\). Rotate to
\[
 X=(W+gsU)/\sqrt{1+g^2s^2},\qquad
 R=(U-gsW)/\sqrt{1+g^2s^2}.
\]
Thus conditional on all \(X\), the sum of \(sXR\) has mean zero
and variance \(\sum s^2X^2\) with Gaussian errors. Cover the
gain chart [0,2] in 4096 cells. The absolute derivatives of
these two sums are bounded respectively by the sums of
\(s^2(U^2+W^2)\) and \(s^3(U^2+W^2)\). Keep the whole cell
when these allowances permit any gain.

**Can an arbitrary constant gain hide a delay?** Use the two
A intervals above, one report at a time. Permit a different
gain for each direction on every start. In each series let
\(J\) take the next value minus the previous one with zero
extension. Subtract the series mean both before and after this
operation. The resulting operator is skew. It removes fixed
offsets. For either lag and slopes constant within series,
\[
 T=\sum U^\top J W=\sum R^\top J X .
\]
Conditional on \(X\), this sum is centred Gaussian with
variance \(\sum\|JX\|^2\), bounded above by the observed
\(\sum(\|JU\|^2+\|JW\|^2)\). Use that upper bound for a
conservative two-sided test. Repeat for the two alignments.
Neither test borrows a simulated field trajectory. Converting
impulse gain to elapsed time still needs a force and clock
calibration.

Allocate 0.0005 each to the six common gain covers and four
time-order tests. The combined family allowance including
the earlier comparisons is 0.0404.

## A forecast chosen before the reply

This supplementary test reuses the relay bookings. The booking
and other tests preceded it. Run lengths were visible in the
verification log during development. The four archived L2 starts
served to choose and check the reader. Fix this comparison before
scoring any new deliveries. It asks a different question from
the retrospective choice above.

**Which launches count?** At each close 0 through 47, follow
reversals of single odd choices in the last ten reports including
the current one. Require at least two vacancies and two doubles
at each close from that choice. With only two opposite unit
changes, both types must still be present on the other prefix.
Thus the next report exists on both. Retain the cases where
a unit from A reaches B, three or more contact steps away,
and neither difference is at A. Require B and its partner to
compare with each other at both homes' first appointment.
The other difference must avoid that pair. The earlier reversal
would therefore change this next pair's parity.

**What can be predicted?** Give the [selector](return_prefix.py)
the past comparisons, three local slots per report and fixed
address chart. Hide the next report. Write \(Q\) for the product
of pair averages for all appointments after removing the
disjoint pairs first at both ends. For a selected first pair
\(i,j\) in increasing address order define
\[
 d_A=(Q_{Ai}-Q_{Aj})/2.
\]
Use one nonzero coefficient of greatest magnitude per A for
each parity. Break ties by the earliest launch, gate order
and lower endpoint first. Do this before reading any reply.

Let \(s_A\) be the next sign of the opening difference on
the selected pair, positive for the lower home. For closing
load minus one at A the predicted conditional signed mean
is \(d_A\) for odd parity and zero for even. Indeed, the
two allocations on an odd pair differ by \((1,-1)\).
All other first choices are independent and the remaining
conditional means follow by pair averaging. Nothing requires
the realized discrepancy to come home. The forecast concerns
the decision at B that the earlier choice at A can enable.

**Two readers.** Score \(T=\sum_A d_A s_A Y_A\) with both
the closing loads less one and the initial loads less one
plus the electric outward sums. Use the electric close averaged
with the next opening mean if available, otherwise the close
alone. Only the reader can use that later opening. These
readings can repeat one relay sign and share contact noise.

Let \(P\) total the squared coefficients over all reports,
and \(V\) total the squares of the within-report sums of their
absolute values. The load score at one report lies within
plus or minus that sum. Its deviation from its conditional
mean has exponential moment at argument \(t\) at most the
exponential of \(t^2/2\) times that report's contribution
to \(V\). Iterate over reports, counting a missing report
as zero. For the electric score add the squared norm of
the contact weights times 1.5 for combined readings and 3
for single readings. These weights are the transpose of
the outward map applied to \((s_A d_A)_A\). Conditional
on all opening differences the extra errors are independent
Gaussians with that total variance. Hence the same exponential
bound after subtracting the realized variance penalty holds.

Divide the total score by \(P\) for the strength. Bound its
error about the sum of conditional means divided by \(P\)
by
\[
 [\log(1000)/t+tV/2]/P
\]
using both signs of \(t\). Use 0.07 for loads and 0.055 for
electric readings. The prediction is one for odd totals and
zero for even. This comparison gives no individual flight
duration. Its four intervals cost 0.002 each, bringing the
combined allowance to 0.0484.
