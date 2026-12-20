# Which contact sent an anonymous reading?

## 1 · What is changed?

The first [ten pulse measurements](FRONT_PLAN.md) have 27 pairs
of contacts with equal vectors of first electric responses.
Use those records for calibration. On L2-4286093, search for
an additional isolated decision at the original or another contact.
From report 1 through report 78, require the same reunion and
single pulse as before. Keep the first such decision per contact.
From this list, greedily choose the contact resolving most remaining
pairs according to the corner prediction, breaking ties by appointment
index. Check all smaller additions to the original ten in this list.
The three selected additions are 86, 8 and 82. Measure their
responses in the same standalone Collider as the original ten.

## 2a · Blind comparison

Use the original 13 contacts as sources on thirteen different
settlements from the first relay panel. The original starts are
known. Withhold all changed histories. The [bookings](locate.json)
give seed, launch label, meter position and original winner.
For each start in increasing order take the first still needed
source in the order of the original ten followed by 86, 8 and 82.
Require a qualifying pulse with at least twelve following reports
and prefer the earliest for each contact. Use each start once.
Verify each complete changed settlement on both laws. Require
the same two opposed changes in transfers and no others. Bind
the earlier unmodified settlements by the original manifests.

Use twelve reports after the launch plus the launch report on
every trial. Read the label of the first changed close, or 13
if none. Shuffle the 480 receiving contacts together across
all thirteen test preparations. The classifier sees just
vectors of delays and the calibration vectors. No angles,
timing predictions, transaction records, assignments, receipt
fields or hardware addresses enter the classifier. Require a
unique exact match. Count correct answers, ties, unseen vectors
and errors. Also compare thresholds of 10⁻¹², 10⁻⁹ and 10⁻⁶
on both panels and rotate the test source order as a control.
Do not optimize the threshold on the answers.

## 2b · Scope

This tests correspondence under a known set of interventions,
a fixed correspondence of output channels across preparations
and common detector draws within each pair. The reader learns
an address from measured responses. An anonymous station
with only one ordinary history lacks these comparisons.
The design supplies neither a dimension nor a conversion to
proper time.

## Follow-up with independent detector draws

The exact timing test loses most addresses at a tolerance of
10⁻⁹. Use the already collected 64 fresh repetitions in the
[two-source design](FRONT_PLAN.md) to test a different reader.
The midpoint results and the detector provenance check are
known. This is a follow-up on one preparation, with no transfer
claim across different initial fields.

For each anonymous contact use just its electric closing record.
Form the double difference of the four sample means. This
removes any background and arbitrary separate response to each
source. Compare against all 480 paired double differences,
allowing either meter sign independently. Select the least
squared error, retain ties and require no one-to-one assignment.
Use prefixes of 6, 46 and 91 reports. Rotate the test setting
labels by one as a control. Check a second control using
another double difference within the same preparation settings,
subtracting the last eight repeats from the first eight and
halving to preserve the error variance.

At 91 reports compare the best likelihood with each candidate's
better sign. Keep every contact within a factor of 46,080,000.
That is 480 tests times 960 signed templates divided by 0.01.
Under the calibrated known means and fresh Gaussian noise the
likelihood ratio of any fixed alternative to the true signed
template has expectation one. Check the coverage and the number
of unique answers. Treat this as a check of the procedure on
reused measurements. Check detector draws separately.
