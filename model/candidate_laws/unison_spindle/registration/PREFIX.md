# Can receivers time two messages with both choices hidden?

**Homes 0 and 319 can recover both choices at the same
distant detectors.** This uses delivered measurements on
settled Unison Spindle spheres. The final law has not been
found. Each receiver reads the same history after delivery.
An answer time here counts local reports supplied to the
decoder. It does not time the delivery itself.

[Design](DESIGN.md#can-both-transmission-choices-stay-hidden-until-scoring)
· [Decoder](prefix.py) · [Results](prefix.json) · [Controls](test_prefix.py)

## 2a · What the receivers get to see

Use the [fourteen reference settlements](README.md#which-readings-are-shared)
with two compensated choices at the same contact. On each
use the first 48 loop reports following each launch. Seven
pairs of windows overlap. A separate [standalone replay](../paired_signals/README.md#what-survives-a-different-numerical-implementation)
checks numerical sensitivity at the same bookings. Keep those
answers separate. The Loom hand changes none of the field records.

Keep the [selection and erased ledger](../paired_signals/README.md#1--how-can-the-choice-be-hidden).
The decoder gets the layout, the initial opening differences,
the selected labels, that ledger and the requested loop
readings. The launch labels exclude the initial openings.
Check that reversing either choice or both preserves the
selection and erased ledger under both legal schedules.
Rebuild all four possible words 00, 01, 10 and 11. Each
forecast for the first window uses a proposed second bit.
Each forecast for the second window uses a proposed first bit.
Neither gets the other answer. Check that the forecasts agree
on every duplicated report within each word.

Keep the same groups of loops on both sends. In the delivered
corner graph use the smaller hop count from the two corners of
the contact. Near means one through three and far means seven
or more. All four measured loop components enter. Treat each
prefix as a question a late receiver can ask of this history.
The disclosure and the selection use later records. The test
does not establish that the receiver had all these settings at
the launch.

## Two readers and their error bounds

Take the tested word's four-component prediction \(p\) and a
rival's \(q\). Under the rival, suppose the loop measurement
\(Y\) has independent Gaussian errors of variance three per
component. In the calibrated comparison the rival's mean is
\(q\). The log likelihood in favour of \(p\) is

\[
 (p-q)\cdot(Y-(p+q)/2)/3.
\]

For the second reader project \(p-q\) perpendicular to
\(p+q\) and call the result \(v\). Keep the difference
unchanged when the sum vanishes. The rival mean can be
any nonnegative multiple of \(q\), separately for each loop
and report. Its dot product with \(v\) is nonpositive since
\(v\cdot q=-\|v\|^2/2\). Use

\[
 v\cdot Y/6-\|v\|^2/24 .
\]

Under the rival the exponential of each score has conditional
expectation at most one by the Gaussian moment formula. Add
scores across the requested loops and then across reports.
Stop at the first successful comparison. The probability
under the rival of ever crossing \(c\) in log score is at
most \(e^{-c}\), by the nonnegative supermartingale inequality.

For a single bit require one proposed word to beat both
opposite-bit words at the same prefix. Use only its own
48-report window. A wrong decision must beat the true word
with one of two wrong-bit words. Set \(c=\log(448000)\)
for risk at most 0.001 across fourteen starts, two bands,
two sends, two readers, two implementations and two wrong
words. To decide the full word use the union of the windows
in order, counting each loop reading only once. Require
one word to beat all three rivals at the same prefix.
With one joint test per group use \(c=\log(336000)\) for
a separate risk of 0.001. Record the lag from the second
launch. A window that runs out counts as undecided.

### What changes when the field calculations disagree?

On the L2-7093 control a comparison of the native eigenvalue
drift with an independent Taylor drift misses a tolerance of
\(10^{-6}\) on 15 of 51,840 entries. The maximum difference
is about \(1.61\,10^{-6}\) in that replay. The code checks
the Taylor forecast against the separate transaction replay
using that same arithmetic. Its predictions can diverge from
the eigenvalue method at late labels.

Allow a rival mean anywhere on the segment from \(q\) to its
Taylor counterpart \(q'\), independently for every loop and
report. Subtract
\(\max(0,(p-q)\cdot(q'-q))/3\) from the calibrated score.
This bounds the increase in its expectation in log units.
For the direction test let the segment also have an arbitrary
nonnegative gain. Drop the loop from that comparison if
either forecast puts \(v\) on the wrong side of zero for
either word. Both bounds on the exponential expectation then
hold for the enlarged families. These are assumptions on
the mean under the trial word. The two numerical predictions
give no general error guarantee on a third implementation.

## When is there an answer?

The [reference measurements](prefix.json) give these first
decision lags in local reports. Each entry gives the range
and then the median among correct answers. For a joint
decision count from the second send. No issued answer is
wrong.

| Band and reader | First | Repeat | Joint | Correct counts out of 14 |
|---|---:|---:|---:|---:|
| Near calibrated | 13–24, 19.5 | 16–28, 20 | 16–28, 20 | 14, 14, 14 |
| Far calibrated | 30–41, 38 | 33–42, 36 | 33–42, 36 | 14, 14, 14 |
| Near direction | 20–31, 26.5 | 22–33, 27 | 22–33, 26 | 14, 14, 14 |
| Far direction | 39–48, 42 | 37–47, 41 | 37–47, 41 | 13, 12, 12 |

On L2-395093 the far direction test misses the first decision
on its own window. The union gives the word 10. On L2-318093
and L2-355093 the same test misses the second decision and
the joint word. Each missing decision appears as null.

Under the calibrated reading the far group decides 11 to
22 reports later than the near one on the first launch.
On the second the differences are 11 to 20 reports. Within
a settlement this delay increases on five repeats, stays
equal on one and decreases on eight. The changes range
from −8 to +4. The threshold is part of the detector.

The two drift methods differ by up to 3.498 in an individual
predicted component on L2-315093, across the four words and
all loops. Allowing both methods leaves every reference
decision unchanged. On the standalone replay it moves the
far repeat and joint decisions on that settlement by one
report. With the wider allowance the two replays give the
same summary table. The original decisions are recorded
where they differ. The squared residuals against the native
forecast for the recorded word use each measured component
once in the union. Under its exact Gaussian model the sum
divided by three has the chi-square law with the number of
components as degrees of freedom. The smallest two-sided
tail among the 56 band checks is 0.00210. An aggregate error
test can miss errors in particular projections.

### A check that needs no predicted noise amplitude

The recorded words are four 00, four 10 and six 11. The
word 01 occurs only in the alternatives and the detector
controls. Under the fair independent opening comparisons
and the four-way selection check, the two erased bits are
uniform given the disclosed settings. If the measured group
contains no information about either bit given those settings,
a fixed joint decoder succeeds on all fourteen independent
preparations with probability at most \(4^{-14}\). Any
undecided word counts as a miss. This comparison uses each
sphere once. It tests lack of all information. It cannot
certify any single answer or generalization to every word.
The analysis reuses the records in the
[earlier comparison](METERS.md), so the quoted risks apply
to the specified rules. They omit the cost of choosing a decoder.

## 2b · What does the interval measure?

The two homes can agree how many recorded reports suffice for
this decision. That gives a reproducible timing comparison for
distant detectors. A noisier reader could decide later even at
a fixed separation. In particular these lags supply neither
a first physical arrival nor evidence for a common increase in
separation. Clocked emissions and receptions at independently
calibrated stations would test a frequency shift. An
[independent reading between the decisions](PERIOD.md)
compares the intervals on these and six further settlements.

## Replay

Follow the [paired setup](README.md#reproduce) for the manifests
and records. From the repository root run

~~~sh
python -B -m model.candidate_laws.unison_spindle.registration.prefix temp/native
python -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison_spindle/registration/test_prefix.py
~~~

Compare the parsed JSON on the archive platform. The case
arrays give launch labels and contact, the true bits and their
binary word index, then lag and decision for the first bit,
second bit and word. The maximum difference compares the two
calculations over all four words. The replay omits a second
copy of unchanged decisions.
