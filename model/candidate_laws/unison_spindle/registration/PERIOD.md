# Can another meter time the two decisions?

**The receivers can compare two marks without using a common
clock.** On fourteen settled Unison Spindle spheres one
electrical estimate gives a shorter interval at the far
group. The estimate allowing rate changes within the interval
also admits a longer one. The final law has not been found.

[Design](DESIGN.md#can-an-independent-meter-time-the-two-decisions)
· [Reader](period.py) · [Measurements](period.json) · [Tests](test_period.py)

## 2a · The two marks

Use the [two hidden choices](PREFIX.md). After settlement,
homes 0 and 319 each recover the first decision of the
calibrated reader on each send. Keep the two separate decisions,
including their numerical allowances. Time the interval between
them at the near group and separately at the far group. At
the original contact time the two launches. Each interval has
its own starting event. For example, on L2-355093 the source
has 32 reports between launches. The near group decides after
17 and 28 reports, which puts its two marks 43 apart. The far
group decides after 39 and 42 reports, leaving 35 between.

Use the transmitting contact and the two disjoint sets of
electric contacts with both corners in the selected band.
At each contact \(e\) after the first mark through the second
take the mean opening minus the preceding closing, \(r_{et}\).
This cancels the electric component. The decoder uses opening
differences and separate loop readings. Under the independent
[Gaussian calibration](STATIONS.md#an-independent-check-from-the-other-contacts),
conditional on the selections and decision marks, the residuals
are independent centred Gaussians. The measurements at the
source and the two groups have no contacts in common.

### Why the choice of marks leaves the electrical errors free

At a fixed contact condition on the earlier field. The two
opening errors have the same variance six. Their mean and
difference have covariance zero and are jointly Gaussian
under the [reference calibration](../../unison_loom/law.py).
Only the difference affects the choice. The level cancels
from the mean opening minus the preceding closing. The
closing error has variance three and enters no later choice.
Each such residual thus uses one opening mean and one
closing error. The next residual uses two new errors.
The loop noise is separate. Conditional on the opening
differences and the loop noises, the marks and selection
are fixed and these residuals remain independent with
variance six. The alternative variance tests below assume
the same separation. Feedback from closings into later
choices would require a new check.

This is a distributional calibration. A saved pseudo-random
seed gives one reproducible experiment. Neither the seed
nor the state of its generator enters the reader. These
residuals measure the noise of the instrument. A stable
noise law alone cannot establish equal physical durations.

### Two ways to time an interval

Let \(V\) be the total variance accumulated at each contact
in a group over this interval. Suppose it is common to the
group. To compare durations, assume a shared variance per
unit duration on that sphere. The unknown scale can differ
between spheres. With \(m\) contacts and \(n\) reports, use

\[
 A=m^{-1}\sum_e\left(\sum_t r_{et}\right)^2,\qquad
 B=m^{-1}\sum_e\sum_t r_{et}^2.
\]

For \(A\), the ratio \(A/V\) is chi-square with \(m\)
degrees of freedom divided by \(m\). The variances may
vary from report to report. If each report has the same
variance within the group and interval, \(B/V\) has the
corresponding law with \(mn\) degrees of freedom. The
readings overlap. The second gains precision from the extra
assumption. The source has just one contact on each sphere,
so individual accumulated squares can lie close to zero.

For two groups use the geometric mean of their ratios over
the \(s\) settlements. Let \(Z\) be the log estimate minus
the log target. The two sets of degrees of freedom divided
by two are \(a_i,b_i\), numerator first. Integrating the
chi-square densities gives

\[
 \log\mathbb E e^{stZ}=\sum_i\left[
 \log\frac{\Gamma(a_i+t)}{\Gamma(a_i)}-t\log a_i
 +\log\frac{\Gamma(b_i-t)}{\Gamma(b_i)}+t\log b_i\right].
\]

For \(0<t<\min_i b_i\), add \(\log 2000\) and divide by
\(st\) to upper-bound \(Z\) at risk 0.0005. Choose \(t\)
using the counts alone. Swap the groups to bound \(-Z\).
Together the outer bounds cost at most 0.001 per ratio.
Each covers the specified set of events under its calibration.
They omit sampling a different set of spheres or marks.

### What changes in the first fourteen?

| Interval ratio | Report ratio | Accumulated squares \(A\) | Individual squares \(B\) |
|---|---:|---:|---:|
| Near over source | 1.0386 | 0.0986–12.1723 | 0.8735–1.3498 |
| Far over source | 1.0032 | 0.0939–11.5470 | 0.8465–1.3072 |
| Far over near | 0.9659 | 0.7778–1.1607 | 0.9415–0.9967 |
| Half far over near | 0.4789 | 0.3822–0.5704 | 0.4631–0.4957 |

For the control, end the far comparison halfway through
its report interval, rounding down. Both calculations
resolve the shortened interval. The actual far and near
groups supply 98,760 and 68,837 residuals. Their estimate
\(B\) gives 0.9688. Divide its bounds by the report ratio.
The variance per report ratio then lies in **0.9748–1.0319**.
A steady variance per report explains the shorter interval.
The standalone replay of the same bookings gives bounds
0.9423–0.9976 for the far over near interval from \(B\).
Its report ratio is 0.9667. This checks numerical sensitivity.

## Does the difference repeat?

Use the [separate comparison](repeat.py) fixed at
`0b3566d18` on the [other 48 pairs](BLIND.md#reproduce).
These records also contribute to the clock studies. No
choice from this sample sets the message decoder. Keep
the same two stopping rules for one implementation. With
up to 48 preparations each decision family's risk is at
most \(0.001(48/28)\) under its calibration.

[Six starts](repeat.json) give eligible pairs. The other
42 have no qualifying pair. Both groups recover all six
words with the calibrated instrument, including three 01
words absent from the first fourteen. The direction reader
leaves one first bit undecided on the far group. It recovers
every joint word. The calibrated far group decides after
the near one on both messages in all six cases.

**The shorter interval fails to repeat.** Two far intervals
are shorter in reports and four are longer. Under independent
fair signs for the changes, the one-sided tail for at least
two shorter out of six is 0.890625. The far over near report
ratio is 1.0239. The electrical bounds are 0.8277–1.5284
with \(A\) and 0.9719–1.0749 with \(B\). For the shortened
control both upper bounds fall below 0.674. The conditions
for stable variance per report remain compatible with
both samples.

## Can the reader reverse the sign?

Stig Norland [compared the separate decisions](https://github.com/StigNorland/OPH-investigations/blob/1b4acede33b34527b2a3ab08bbf78f1b4af7749d/docs/OPH-AUDIT.md#what-the-latest-clocks-can-tell-us)
on both sets of Spindle records. For each group, add the
second decision lag to the launch interval and subtract
the first lag. The [calculation](decision_intervals.py)
checks these report counts against the intervals used by
the electrical meter. Each row gives the geometric mean
of far over near with the calibrated reader. The last
column drops one history at a time to measure sensitivity.

| Histories | Far shorter / equal / longer | Far over near | Omitting one |
|---|---:|---:|---:|
| First fourteen | 8 / 1 / 5 | 0.96589 | 0.95511–0.97869 |
| Six further starts | 2 / 0 / 4 | 1.02388 | 0.98826–1.05400 |

The [first run manifests](README.md#which-readings-are-shared)
cover the original settlements and the separate numerical replay.
The [second run manifests](BLIND.md#reproduce) cover the 48 further
starts. This comparison uses the saved [initial decisions](prefix.json),
[intervals](period.json) and [repeat](repeat.json). Run
`python -m model.candidate_laws.unison_spindle.registration.decision_intervals`
from the repository root to obtain the individual omissions and signs.

Only omitting L2-449093 brings the second mean below one.
These ranges describe the recorded samples. They carry
no confidence level for other preparations.

On sixteen histories each reader recovers the two bits
separately in each group. On four others the far direction
reader lacks a separate mark. It recovers the joint word
on two of those four. Three of the sixteen give opposite signs for the
far interval minus the near one. On L2-288093 the calibrated
reader counts 39 reports near and 40 far. The direction
reader counts 41 near and 38 far.

On L2-407093, contact 141 sends 00 at reports 36 and 88.
Homes 0 and 319 can each run both readers on the same loops.
Both readers recover both bits. For each launch subtract the
near decision lag from the far one, in reports.

| Reader | Near lags | Far lags | Far minus near | Change |
|---|---:|---:|---:|---:|
| Calibrated | 16, 17 | 34, 36 | 18, 19 | +1 |
| Direction | 21, 26 | 42, 39 | 21, 13 | −8 |

The standalone replay of the first fourteen gives the
same two reversals. On L2-434093 among the six further starts,
contact 90 sends 10 at reports 8 and 42. Both readers again
recover both bits. The two changes are −2 and +3.

### How stable would the detector have to be?

Try to split each decision lag on L2-407093 into a delay
common to both readers in that group and a nonnegative
wait particular to the reader. Let \(N,F\) be the changes
in common delay at the near and far groups. Allow each of
the four waits to change by at most \(e\) reports in either
direction. The table requires

\[
 |1-N|,\ |5-N|,\ |2-F|,\ |-3-F|\ \le e.
\]

The far pair requires \(2e\ge5\). Subtracting the near
bounds from the far bounds gives
\(1-2e\le F-N\le -8+2e\). Hence a constant gap requires
\(e\ge4\), and an increase by one requires \(e\ge4.5\).
All three bounds are sharp.

| Allowance | Near common delays | Far common delays | Change of gap |
|---:|---:|---:|---:|
| 2.5 | 10, 13 | 22, 21.5 | −3.5 |
| 4 | 10, 11 | 22, 23 | 0 |
| 4.5 | 10, 10.5 | 22, 23.5 | +1 |

Subtract each entry from the corresponding observed lag
to get the required wait. [Lean](Latency.lean) checks the
implications and examples over rational report units.
The examples match the decision marks alone. They leave
open which delays the full field records admit. An
independent measurement of the waits could discriminate
between them.

## 2b · What remains to measure?

The decision marks and an independent electrical reading can
be compared on the same settlements. A later decision can
follow from lower signal strength at a fixed distance. Even
the delays from the two readers on the same group differ.
A frequency comparison requires an identifiable repeated
source, measured response delays and an independent relation
from the meter variance to physical duration. These records
do not select a sign for a change in physical range.

A [separate test of the earliest reliable decision](../signal_time/README.md)
fixes the risk for each of the four words. On one contact
changing the allowed risk alone reverses the sign with the
same reader. That test uses different marks and keeps the
two comparisons here intact.

## Replay

To check the intervals and both readers using only the
saved reports, run from the repository root

~~~sh
python -I -B model/candidate_laws/unison_spindle/registration/decision_intervals.py
~~~

Use the [original records](PREFIX.md#replay) and the [separate
48-pair archive](BLIND.md#reproduce). The first reader takes
the recorded decision lags from the checked prefix file.
The second recomputes its decisions directly. Compare the
parsed outputs on the stated platform.

~~~sh
p=model.candidate_laws.unison_spindle.registration
python -B -m "$p.period" temp/native
python -B -m "$p.repeat" temp/validation
lean model/candidate_laws/unison_spindle/registration/Latency.lean
python -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison_spindle/registration/test_period.py
~~~
