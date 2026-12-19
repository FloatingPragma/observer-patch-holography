# Which delays can the meters themselves hide?

Use the two [hidden transmissions](../paired_signals/README.md)
already measured on the fourteen qualifying reference Spindle
settlements. Leave the choice of pairs, cuts in the corner graph
and report windows unchanged. Compare both deliveries again.
This analysis is retrospective. The rate and gain tests do not
assume a geometry. The final law has not been found.

## 2a · Calibrate before interpreting the response

* For each send and band use 48 following local reports. For
  charge take homes with all three corners inside the band.
  For loop force take contacts with both corners inside.
  Count identical reports once. Use a constant nuisance offset
  per meter in a window. Combine preparations externally.
* For charge compare the net excess in the transactions with the
  divergence of the electric level. Average a closing and the
  next mean opening when both exist. Keep that next opening
  inside the 48 reports. Use the resulting 47 levels.
* For the circulating force compare the loop readings with
  the change between electric closings after removing recorded
  transfers. Use the changes between mean openings as separate
  guides to select the projections. Form differences entirely
  inside the window. Make the comparison without propagating
  any link or using any predicted arrival time.
* Let each comparison have a separate free positive gain times
  an arbitrary nonnegative distribution of offsets from −6
  through +6 local labels. Positive means a later electric
  response. Use simultaneous projection tests at risk 0.001
  within each comparison. Bound the mean offset and test a
  zero-offset response. Keep weak, empty and unbounded results.
  Repeat with a deliberately displaced electric meter, one report
  late. Carry through the overlap between the readings and drop
  labels at a boundary instead of wrapping.
* Compare the change in the far minus near delay across sends.
  Any claim about a delay outside this class needs new evidence.
  In particular a common latency affecting both readers could
  leave their relative delay unchanged.

## 2b · Physical interpretation

The response centroid in the previous test involves all four loop
quadratures. Only one linear combination enters the electric kick.
Check what that restriction allows before using the calibration.
A displacement in labels still needs a relation to a physical
clock. A change in the centroid of a truncated signal need not
equal a change of travel time.

## Can both meters read the original message?

The calibration alone cannot answer this. Reopen the same
fourteen pairs. Hide each decision separately as in the
[first detector](../paired_signals/choice.py). Compare the
loop force with the change between electric closings on the
same contacts as above. Both readers use lags 2 through 48.
Use only contacts inside the band, excluding the sender.

Project both readings on the same direction at each lag. Use
the unit difference of the predicted forces perpendicular to
their sum, omitting a half contrast of norm below 0.0001.
Score the sign of each sum and report the pooled signed sum
and centroid with the full noise covariance. Test equality of
the two pooled traces. Give individual tests at risk 0.001.
Check the result in the standalone kernel too. These are new
projections on old reports. They require a model of the field
to aim the detector. The calibration above does not.

## What did the local hands show?

Compare the hands of the homes in the charge test in each
48-report window. Count complete intervals between signs only.
For a local comparison discard any interval with a transfer
of the hand. Compute the pulse products entirely from that
home's three opening contrasts. Compare with the matched Loom
controls. Include every allowed phase in the first turn and
state the whole-turn ambiguity. At risk 0.001 per panel,
compare the signed loop centroids expressed in local turns
under a constant rate within each panel. Do not equate the
two clocks' zeros. Keep their uncertainties separate.

Also reopen the electric calibration in each window at zero
relative delay. Estimate the electric kick from the same
contacts, excluding both endpoints of the window as needed
for differences. Compare the hand and field standards for the
same deliveries. Use the existing [clock comparison](../clock_drift/README.md)
with all positive kicks. Include any unbounded conclusions.

## Can an owner time repair with a final sign and an unknown delivery time?

The local repeat gives only eleven signs across the two
bands. Use each home's private sign on sealing. Admit all
owners on the fourteen paired spheres whose final reset lies
one to 48 labels before the end of repair. Count preparation
as reset zero. These windows end at the last active report.
Keep them separate from the transmission windows. Check the
two bands separately as well. Test the same rule on the
other 146 bookings as a separate sample of late intervals,
including the eligibility count for each. Use matched Loom
signs as a control.

Allow each owner a different arbitrary phase for each free
frequency after the active reports. Leave the doublet phase
unrestricted during repair too. For a common active triplet
angle cover a full turn at risk 0.001. Derive a probability
interval from the three analyser amplitudes. Use the closest
probability to the ordinary forecast as the denominator of
a likelihood ratio. Widen the probability intervals over
each angular cell before choosing that denominator. Also
test a stopped active triplet and give a bound for rates
that can vary freely at each active label and owner.
The control permits independent phases at exactly the
same places. No seal answers enter the choices of tests.

## What survives in shared records alone?

Compare the public active signs from the same 146 preparations.
Test complete intervals of one to 48 labels ending in a sign
at a home where the hand stayed from preparation or reset.
Keep the doublet phase free for every sign. With no delivery
step the two triplet components enter coherently. Use the same
probability bounds and risk. Test all eligible intervals and
those wholly in the last 48 active labels on histories of at
least 48 labels. Compare Loom. Keep the two samples separate
from the private signs. In the late group measure the electric
kick on the same settlements through the last active closing.
Repeat the clock comparison across successive windows on the
subset with at least 96 labels.

## Can exchanged hands disclose an active turn?

The shared stationary signs leave a stopped hand in the
confidence set. On the same 146 preparations use exchanged
hands. Keep the arbitrary doublet phase per sign. Compare
the first label, where all links are given by the opening
contrasts, against the readings through label 48. For the
latter use the link calculation from the delivered contrasts
and transfer words. Compare the native field update to the
independent Taylor implementation. Enlarge the amplitude
interval by the discrepancy bound, keeping all signs.

Separate arrivals retaining a vacancy or double from other
arrivals. Also test the two signed charges separately. Count
an exchange even if the path returns to its starting home.
Compare two consecutive 24-label spans on the same settlements
that reach label 48. Include only reset intervals wholly in
each span. Treat each test at risk 0.001. Record the matched
Loom control and any lack of timing information.

## Can an electrical calibration transfer across these two windows?

Use the same 88 complete histories and labels 1–24 and
25–48 as for exchanged hands. Compare the electric kick on
each window, including the last closing. At the ordinary
kick use the three position and five direction comparisons
of the [clock survey](../clock_drift/uniformity.py). Test
them separately and together. Recompute the field projections
with the opposite contact convention. Compare measured turn
per kick between windows for all transfers and separately
for retained charge. Use the same angle cover and individual
risk 0.001. Keep the two rates free. Do not equate growth
of the surveyed region with change in this ratio.

## Can receivers learn both turns without either rate as input?

Fit the two complex unit phases and their cross term as six
independent real coefficients. Use one-label exchanged hands
ending in unit load on the 146 non-paired Spindle settlements,
through label 48. Use the same records for a separate fit on
Loom. Keep the port and detector calibration. Supply neither
free turn in the fit. Check rank, conditioning and unit-phase
consistency. Report simultaneous finite-sample Hoeffding
intervals with risk 0.001 per fit. Normalize the low and high
estimates only for predicting fresh signs.

Freeze both learned forecasts before running the standalone
Collider on 48 new L2 starts at 426093 through 473093 by
thousands, Spindle and Loom. Keep every settlement. Verify
the two independent deliveries and compare the integer
histories and the field records. Use through label 48 or
settlement. Fit nothing on the test signs.

Compare likelihoods for the charged arrivals on these
settlements under the learned forecast, both turns stopped,
each turn stopped separately, interchanged laws and a
receiver count in place of the transported reset count.
For that last alternative test the commuting doublet phase
alone, leaving the full triplet sequence in place. Separate
vacancies, doubles, the first report, intervals longer than
one label and arrivals after transfer across multiple
contacts. Report the first two moments of predicted sign
errors and test the learned forecast itself against a fixed
mixture of nearby rates. Retain every failure and inconclusive
comparison. Use risk 0.001 per stated test.

Also test the charged triplet turn on the new sample with
the doublet phase arbitrary for each answer. Use the learned
forecast for the likelihood numerator. Compare the angle
with the fit on unit loads. The same turn on both would
support a shared instrument calibration. A rest energy needs
a species-specific reading.

The one-label fit admits broad phase intervals. Before any
fresh run fix a second forecast using all unit-load arrivals
through label 48, including those with a longer reset age.
Start at the one-label estimates and maximize binary log
likelihood locally over two free angles. The second forecast
assumes a constant turn across ages. Test both forecasts on
the same untouched charged sample and keep both results.
Perturb each angle by zero or plus or minus one step, with
steps 0.005, 0.02 and 0.08 radians. The forecast check uses
the equal mixture of the 24 alternatives that change at
least one angle. The fitted phases and the two laws'
programmed angles remain distinct inputs.

## Can an extra turn distinguish the two charged arrivals?

On the 48 test settlements compare unit-load arrivals,
vacancies and doubles. Let each have two freely varying
constant angles. Test the full two-angle square per class
without assuming a frequency ratio. Bound the smallest
and largest differences in each measured angle relative
to the unit-load class and to the opposite charge. Keep
wrapped alternatives. State the bounds modulo a turn.

Use the six one-label projections and directions formed
from the expected answer and its two sensitivities at the
frozen constant fit. Include separate directions on ages
one, two through four, five through twelve, and older.
Use simultaneous Hoeffding bounds at risk 0.001 per class.
Keep all cells where the contrasts permit the measured
sums. Count the analogue on Loom as a control. An extra
turn in this measurement is one possible effect of a
species distinction. No reading by this test identifies
a mass or rules out effects below its resolution.

## Can an extra phase per crossing hide in the clock fit?

This follow-up reuses the 48 test settlements. Keep the two
published forecasts frozen. On exchanged hands retaining a
vacancy or double, let the commuting block acquire an extra
angle per exchange. Allow both rates to vary too. Compare
the whole charged sample and each charge separately, on
Spindle and Loom. Test every angle modulo a turn. Invert
the joint sign likelihood against the frozen all-age forecast
at risk 0.001 per group. Use a lower bound for exclusion
and check points directly. Retain all unresolved regions.
Check the result against a known shift of the detector
reference and a phase common to all five components.

An exchange count is available to the two receivers. Its
conversion to a physical length is open. An additional
rotation on one block would change the observed interference.
A common phase has a different experimental meaning.

## Can both ends time two transfers as their views grow?

Use the same 48 Spindle and Loom validation pairs, through
label 48 or settlement. This is a follow-up. Count reciprocal
exchanges before reading signs or meter residuals. Use the
ordered appointment partners and verify the paths at both
ends. Keep the first and last exchange of a retained load
with the same sign on the same directed contact. Both hands
must cross exactly once at each endpoint event. Require the
distinct origins in each station's active ancestry to at
least double between these events. Use disjoint stations per
settlement, giving priority to longer intervals then higher
source, destination and load. A count of histories is a
selection criterion. It has no assigned physical length.

Assign every reset interval after the first event through
the second to the home doing the free turns. Read the sign
where its hand arrives. Verify coverage of every label
independently at both stations. Allow the source and the
destination two unrelated constant turns each. Test each
pair over a full period using the frozen all-age forecast,
without identifying a number of windings. Compare the
receiver and emitter periods only on specified branches.

As a second instrument use each station's two other electric
contacts. Omit a reused meter at both ends. Test equal noise
variance per report between the stations and between earlier
and later parts of the same interval. Divide each interval
into equal halves, leaving out the middle report when odd.
Contrast a stable variance with a rate that grows as the cube
root of the distinct origin count. Use a free common scale.
Also compare the same alternatives for both hand frequencies
at their frozen calibration at full coverage. Each comparison
uses risk 0.001. Keep the matched Loom control separate.
No clock is a distance without a tested propagation rule.

## Can both transmission choices stay hidden until scoring?

Return to the 14 repeated contacts with 48 reports after
each send. Use all four predictions for the two choices,
with both concealed at once. Compare results on the reference
and standalone replays. Use the same near and far groups.
Start each decoder at the first loop reading after its own
send, even if the windows overlap. Keep the first decision
and every failure. No borrowing the other answer. The
selection and disclosure rules concern a retrospective
reading after delivery.

Compare a calibrated Gaussian likelihood with a second
reader that removes a free gain on the common direction for
each loop and label. In the latter test use half the
projected difference as the signal for a unit gain, with
independent noise of variance three. One proposed word must
beat both words with the other tested bit at the same prefix.
Use risk 0.001 across the 14 preparations, two sends, two
bands, two readers and two replay implementations. Allow
both wrong words against the true one and all stopping
times. Also test the two sends read together on the same
group, with each physical loop reading counted once. Use a
separate risk of 0.001 across the same comparisons and all
three wrong words. Check a reversal of the answer and a
missing signal. Record the delay in reports to a decision.
A decision time can vary with noise and pulse shape.

## Can an independent meter time the two decisions?

Use the first separate calibrated decisions under both
field calculations. Read the interval between them at the
same near and far groups of the fourteen settlements. Also
read the interval between launches at the source. Keep a
contact in a receiving group when both its corners belong
to that group. Use the sending contact at the source.
Check disjointness and retain all failures. The events
are the detected marks in this experiment. They need no
simultaneous starting signals.

Take mean openings minus the preceding closings between
the marks. Square the accumulated residual per contact
and average over the contacts. This tests integrated
variance even for varying rates within the interval.
Also sum individual squares before averaging over contacts.
That comparison tests a common variance per report in
each interval. Compare all three pairs of instruments
by the geometric mean of the fourteen duration ratios,
allowing a separate common scale on each sphere. Invert
the log chi-square error bound at risk 0.001 per ratio.

Report the ratios of the label counts separately. Repeat
the comparison at the standalone bookings. As a sensitivity
control, halve the far interval at its midpoint, rounding
down. An interpretation as a frequency shift also needs
calibration of the source and station response delays.

## Does a shorter far interval repeat?

On the fourteen contacts the estimate for the far interval
divided by the near one falls below one. Check this direction
on the 48 other [paired settlements](BLIND.md#reproduce).
They were used to measure clocks. No messages from them enter
the choice of reader. Apply the same selection, detectors,
two numerical forecasts and cutoffs. With one implementation
and at most 48 starts, multiply each original error budget by
48/28 as an upper bound. Keep absent pairs, short records,
undecided cases and errors in the output.

Use the two individual calibrated decisions. Time every
complete pair including any wrong decision. Repeat the two
electrical estimates and the shorter control. Divide each
duration ratio by the matching report ratio to test a change
per report. Keep a tie if either measurement allows equality.
Also compare the signs of the delay changes across spheres,
giving a zero no vote. Test shortening under the fair-sign
null with a one-sided binomial tail. The comparison targets
this detector and carries no assumption of cosmic growth.

## Can an arbitrary calibration of the receiving station imitate transport?

The test on 426093–473093 changed just the waiting count.
We also explored grouping the same answers by the station's
wait, the charge, the crossing count, the analyser parity
and the local report label. For a separate test, use L2
474093–521093 in steps of 1,000 on both standalone laws.
Keep all exchanged signs with retained charge through local
report 48 or settlement. Use the same frozen all-age unit
load forecasts. Never adjust them on this panel.

Allow a separate constant triplet rate and arbitrary total
doublet phase in every group. Test these groupings on each law.

* Group by the receiving wait alone.
* Add the sign of charge, number of exchanges and analyser parity.
* Add the local report label to the preceding grouping.
* Group by receiving wait and the exact receiving home.
* As a reverse check group by incoming reset count, charge,
  exchanges and parity. Aim this test with the waiting forecast.

Subtract the diagonal power. Within each group project the
forecast for the incoming count off the real and imaginary
columns of all triplet differences and all triplet to doublet
products. Use the waiting forecast only for the reverse check.
Concatenate the residuals and normalize once. Bound leakage
by the sum of absolute complex inner products by group.
Test the positive direction with the weighted Hoeffding
bound at risk 0.0001 each, 0.001 total. A missing contrast
cannot reject. Also check that changing the sign answers
leaves the weights unchanged, and compare the calculation
with direct rotations at unequal angles in the groups.

## Does a charge carry evidence of a turn while held at one home?

Use the two [matched samples](BLIND.md#reproduce) for a
follow-up. Their signs have been used in earlier tests.
Take the active records through report 48 or settlement on
each sphere. Keep every single crossing with a charge
retained from the opening through the final read. Start
at preparation or the latest sharp reset of that hand.
Require zero or one complete report without firing before
the transfer report. Remove every case with a meeting of
equal charges along this path. Check sign and identity by
following the contacts backwards. Keep the two charges
distinct. No duration or physical position is assigned to
a home.

Allow one triplet and one doublet angle during a complete
report at the same home. Allow two more during the transfer
report. Each triplet turn precedes the pulses in its report.
Test the two held angles separately. Allow unknown phases
on the transfer report in each group of charge and analyser
parity. For the doublet test these phases are common in
distribution to held and immediately transferred charges
within a group. For the triplet test use only held charges.
Compare the two charges together and each alone on both laws.

For each trial angle project the learned all-age forecast off
the nuisance columns as in the receiving test. Cover the
whole circle, bounding variation across angular cells.
Use a one-sided projection bound at risk 0.0001 per test,
0.0012 for all twelve. Include zero, both learned angles
and a known added turn as controls. If all angles survive
give that result. Rotation of a supplied meter at a fixed
home still needs a physical interpretation.

On the same held readings, compare the charge at that home
using the outward electric sums at the closing of the quiet
report and at the next opening. Use the mean opening so its
error is independent of the transfer decision under the
Gaussian calibration. Add the opening inventory relative
to one. Repeat on homes prepared with one, where that
correction vanishes. Pool separately by charge, allowing
for simultaneous neighbours. Give simultaneous two-sided
bounds at risk 0.001 across the eight means.

For comparison repeat the angle and charge tests separately
on the 146 earlier calibration settlements. The learned
directions use unit-load answers, disjoint from the tested
signs under the independent binary calibration. Both panels
are follow-ups on previously examined archives. Keep the
same windows, power limits and all failures.

## Does a hold add more phase to a charged hand than to its partner?

Use the two [matched archives](BLIND.md#reproduce) and the
[earlier 146 preparations](README.md#which-readings-are-shared).
This follow-up reuses the same settled L2 histories. Learn a
new prediction from unit arrivals one report past reset with
at least two crossings. No single crossing trains this
prediction. Use the same fit on every test group of its law.

Start at the [charged crossings](HOLD.md) through report 48
or settlement. Require the unit hand to cross back through
the same contact, with one crossing in each direction and the
same opening and closing load on each path. Keep zero or
one quiet report on either path. Check the two previous
resets and the charge identification. Keep all four pairs
of incoming ages. Use both signs at each exchange once.

Estimate a separate total doublet phase in each direction
and for each of the four pairs. Allow both triplet turns
to vary independently where present. With the opposite hand's
age fixed, compare one hold against immediate departure.
With incoming age fixed, change the receiver's own wait.
Compare the two incoming effects at each common receiver
wait to test a phase specific to the charge. Keep vacancy
and double results separate. Also test a common response
across the two charge signs.

Use the frozen prediction as the numerator of a likelihood
bound. Cover all angles modulo a turn. Require simultaneous
coverage for the eight total phases within each table at
risk 0.001. Keep disjoint alternatives when subtracting
them. Test the direction of the count with a separate
receiver-only prediction and test the fixed prediction itself
against changes on quiet charged hands. Check what happens
if the detector can add an offset depending on both charge
and incoming wait. Verify both histories and sign orders
against an independent path reader. Keep incomplete
comparisons and give no species name from this test.

## What survives a different phase at each appointment?

Compare the two directions of one exchange directly. For a
given pair of reset ages, keep only the difference between
the total doublet phases constant. Allow any common offset
per exchange, including one correlated with the settings.
Calibrate the triplet separately. Use the Spindle and Loom
triplet settings of the corresponding executables and
repeat with the triplet angle from the disjoint unit fit.
State the dependence on either calibration.

Use the full circle. Compare both immediate departures with
both held to measure a difference of turns. When only one
hand waits, test the direction of its effect. Use both charge
signs together and also separately. Allow risk 0.001 across
the four phase differences within one comparison. Include
the possible signal from a detector sensitive to the role of
the hand. Use altered signs on the same settings to check the
response to a known extra rotation and to shared drift.

As a follow-up, free the triplet rate over its full circle,
keeping it common to the hands within one age group. Test
whether the paired signs distinguish one quiet report from
immediate transfer under both changes together. Allow a
constant phase difference between the two roles. Use the
same four groups and account for all separating directions
used to reject a single candidate rate and difference.

## Can a detector that remembers the wait imitate both turns?

Earlier charged signs suggested a useful contrast with a
separate calibration at each receiving home. Use a new
paired L2 panel of 288 starts, seeds 642093 to 929093 by
thousands. Use both deliveries, to homes 0 and 319. Take
only [held charges](HOLD.md) with one quiet report followed
by one crossing through report 48 or settlement. Keep all
settings, counts and exclusions. Analyse each sign once.

Test a stopped triplet during the quiet report. Let the
final triplet and total doublet angles vary together, freely
and separately by directed contact and charge. This allows
a different calibration from that of the immediate transfers.
Also report the test with one calibration per destination
and charge, and the limit with independent angles at every
reading. Use independent signs conditional on the settings.
Hold the recorded port operations, link, reset and analyser
fixed. Test the same hypotheses on matched Loom signs.

Use the earlier Spindle unit-load forecast for both laws.
Choose all likelihood factors from the settings alone.
Bound the largest expected product for the whole family of
allowed angles, including mixtures within each group. Give
the resulting lower bound on log evidence against stopping,
including the joint test and each charge separately. Use
risk 0.001 across the 18 comparisons. Give the range around
zero covered by the same test, and check the learned angle.
Keep any equivalent detector explanation explicit.
