# Can receivers measure a slower clock on a returning charge?

**The electrical difference survives the identity check.**
Homes 0 and 319 in Unison Spindle can follow 11,822 returns
without an equal-charge meeting. They resolve a difference
even for vacancies and doubles separately. Counting the
transfers alone predicts a difference inside the error bounds.

**The electrical rule fails as a universal clock for the hand.**
Keep the calibration learned on unit loads. On the two arms
of the journeys the signs leave all eight proposed conversions
possible. The 476,784 other signs exclude all eight. The final
law has not been found.

[Design](DESIGN.md) · [Reader](report.py) · [Measurements](report.json)
· [Checks](test_reunion.py) · [Placement proof](Placement.lean)

**[Does the field keep responding during a wait?](FIELD.md)**
On 11,991 fresh returns the two receivers can follow a field
change on contacts carrying zero transfer. In 2,646 waits
they also receive the later sign of the hand. In Spindle
the pooled signs distinguish a turn during the wait from
the tested final rotations that depend on the wait length.
Individual detector calibrations leave little power.

## 2a · What the receivers compare

Use the [288 paired L2 starts](../registration/LOCAL_TURN.md#replay).
On each sphere both receivers can read the same active records
at settlement. Count each answer once. Pool the separate
preparations externally. The Loom control keeps the transactions
and electric measurements fixed and changes the free hand.
The sample has served other tests. The risk allowances below
apply to the specified procedures on the conditional detector
laws. They do not cover a search over experiments on these data.

[Trace a charge](journeys.py) by the [original rule](../REUNION.md#1--how-the-charge-comes-back).
Start at its first occupation of the departure address and
stop on the first return. Cancel shared reports through the
exchange that separates the two arms. Trace the traveller
backwards through all the contact slots as a check. A vacancy
or double can meet a like charge between two reported
addresses. An unseen tag could then leave with either one.
Drop the whole trip in that case, even if the meeting came
during the shared wait.

| Sequential filter | Trips removed | Trips left |
|---|---:|---:|
| All first returns | 0 | 25,880 |
| Finish beyond report 48 | 5,987 | 19,893 |
| Equal charges meet | 8,015 | 11,878 |
| A free turn was already used | 56 | 11,822 |

Prefer earlier returns, then earlier first occupation, then
lower home address. Keep 5,780 vacancies and 6,042 doubles.
Selection uses the transactions and read mask. Withhold signs,
opening averages, closings and loop measurements.

Each arm begins with a fresh reset. On every subsequent report
one free turn precedes the contacts. The last exchange of a
hand may take its sign to a different address. Assign its
entire wait to the address where it opened. Count every reset
up to and including the closing exchange. Verify the record
order independently by permuting the opening addresses.

| Arm | Signs | Free turns covered |
|---|---:|---:|
| Home | 13,774 | 26,672 |
| Traveller | 23,739 | 26,672 |

These are trains of reset hands. There is no single coherent
phase carried through the trip. The free turns count operations.
They have no conversion to seconds here.

## How much does the transfer itself explain?

Use the [two electric meters](../REUNION.md#2a--infer-the-proposed-rates-from-the-meters-alone)
and their [joint covariance](electric.py). On the three contacts
at an opening let \(I\) be the mean impulse and \(J\) the
recorded transfer. Compare home minus travelling values of
\(\exp(-a\|I\|^2)\). The endpoint takes \(a=1/48\). The
integrated reader takes the 32-point Gauss–Legendre average
for \(a=s^2/[24(1+s^2)]\) on the unit interval. The table gives
totals and simultaneous bounds rounded outwards. The last
column replaces \(I\) by \(J\) on the same recorded paths.

| Reports used | Endpoint | Integrated | Transfers alone, same order |
|---|---:|---:|---:|
| Current, all | 166.10 [128.96, 203.25] | 71.70 [55.84, 87.56] | 182.69, 78.62 |
| Current, vacancy | 84.38 [57.09, 111.68] | 36.45 [24.31, 48.59] | 90.28, 38.85 |
| Current, double | 81.72 [54.43, 109.00] | 35.25 [23.11, 47.39] | 92.42, 39.77 |
| Preceding, all | 159.89 [122.65, 197.13] | 69.06 [53.17, 84.94] | 184.74, 79.51 |
| Both triples quiet | 1.16 [−12.54, 14.86] | 0.51 [−5.14, 6.16] | 0, 0 |

For example, the endpoint difference after subtracting the
transfer prediction lies in [−53.74, 20.55]. Removing \(J\)
from each impulse **before** applying the exponential gives a
different comparison, −5.67 [−39.32, 27.98]. Neither resolves
an additional contribution. This tests the contrast. It leaves
room for substantial circulation on individual contacts.

For a check take travelling minus home squared impulse divided
by 18. Expand \(I=J+C\). The transfer term 491.06, circulation
term −15.59 and cross term −24.86 give 450.61 before rounding.
The last two terms have error allowances 93.94 and 42.96.
Keep the full covariance when collecting repeated contacts
within a report. Use the [Gaussian bound](../REUNION.md#a-finite-bound-with-shared-contacts)
for each sign of each contrast, with prices \(2^{-4}\) through
\(2^6\) in powers of two. Use
\(t=\log(2\cdot11\cdot12\cdot7/0.001)\) for twelve panels
and seven contrasts. For the linear cross term use the
Gaussian radius \(\sqrt{2t}\) times its standard deviation.
The family risk is at most 0.001 under the calibrated
independent meter errors across reports and preparations.

### Why the quiet control counts once

Use the preceding report **at the current address** for the
second placement. Index each exchange by its opening and
closing addresses \(u,v\). Extend the first sum to departure
and the shifted sum to return. Each extra term is zero
because the traveller is at home. The current minus preceding
difference is then the sum of \(r(v)-r(u)\) at each exchange.
A move requires a transfer at both ends. If both triples must
be quiet, both placements drop every move and agree on every
hold. This gives the [same sum](Placement.lean) for any rate
function. The 2,839 quiet pairs supply one control.

## 2b · Do the signs measure the proposed durations?

Use the [earlier calibration](../registration/BLIND.md) of
the two turns on 146 other starts. Take the representatives
nearest zero. Hold the port action, transfer, reset and
analyser fixed. Reconstruct the predicted electric impulses
from opening differences and transactions. The measured
meter errors above never enter this forecast. Multiply both
angles by each proposed local rate and propagate each hand
between its actual resets. The current placement uses the
same report retrospectively. The preceding one starts with
unit duration. The normalized controls divide each series
by its mean across all homes and the whole prefix.

[Compare](hands.py) ordinary to scaled sign probabilities.
The table gives lower estimates of natural log likelihood
ratios, rounded for display. Give each rival an extra
\(10^{-7}\) probability on the observed answer, capped at one.
Each fixed ratio has expectation at most one under its rival
by summing over both answers at every reset. This uses
independent signs given the settings. With two laws, three
groups and eight alternatives use the cutoff
\(\log(48/0.001)=10.779\) rounded up. Dependence between
tests is allowed.

| Placement | Rate | Spindle home | Traveller | Other | Loom other |
|---|---|---:|---:|---:|---:|
| Current | Endpoint | 7.84 | 1.79 | 276.10 | 62.57 |
| Current | Integrated | 2.44 | −0.20 | 44.91 | 7.44 |
| Current | Normalized endpoint | 5.02 | −0.07 | 80.95 | 32.30 |
| Current | Normalized integrated | 1.62 | −0.59 | 11.88 | 7.90 |
| Preceding | Endpoint | 5.99 | 2.62 | 254.80 | 54.66 |
| Preceding | Integrated | 1.90 | 0.31 | 44.17 | 6.14 |
| Preceding | Normalized endpoint | 3.41 | 0.93 | 80.30 | 29.61 |
| Preceding | Normalized integrated | 1.13 | −0.06 | 14.97 | 7.48 |

The [second calculation](audit.py) uses the opposite
transactions, projector rotations and a 48-point average.
The largest discrepancy across the checks is below
\(2.1\,10^{-9}\) in probability. Both use the same electrical
forecast. These checks use floating point.

Let each arm instead have its own two constant angles. Cover
the [full circles](../registration/intervals.py) with the
[quadratic likelihood bound](../registration/crossing.py),
using cutoff \(\log(4/0.001)\) for four regions. On the
branch around the calibration, the outer bounds on the
Spindle traveller to home ratio are [0.381, 1.998] for the
triplet and [0.772, 1.206] for the doublet. A common pair
remains possible. The Loom triplet interval includes zero
on both arms. Whole turns remain unresolved.

### Could a better test on just the arms decide?

Give a test all 37,513 matched signs and their settings.
Call the ordinary product law \(P\) and a scaled one \(Q\).
If the probability under \(Q\) of reporting the ordinary
clock is at most \(\alpha\), Hölder's inequality bounds the
probability of that decision under \(P\) by

\[
 \left(\alpha^{s-1}\prod_i
 [p_i^s q_i^{1-s}+(1-p_i)^s(1-q_i)^{1-s}]\right)^{1/s}.
\]

Here \(p_i,q_i\) are the two plus probabilities. Apply
Hölder under \(Q\) to the likelihood ratio and a decision
in [0,1]. Independence gives the product. Take the smallest
bound for \(s=17/16,\ldots,64/16\) in steps of \(1/16\).
At size 0.001 the power against the current integrated
clock is at most 16.02% in Spindle. Against the normalized
preceding integrated clock it is at most 3.56%. The bound
for the raw endpoint clocks is uninformative.

The signs constrain a universal coupling to a calibrated hand.
They leave a rate confined to the traveller, other calibrations
and independent clocks open. To infer proper time the receivers
need an independently calibrated instrument on these same
departures and returns. Neither the number of reports they
acquire nor the electric contrast establishes expansion or
a particle identity.

## Replay

Follow the [Collider instructions](../registration/LOCAL_TURN.md#replay)
to create the matched archives. The [source](../registration/local_turn.json)
pins the Collider, both manifests and the calibration.

~~~sh
p=model.candidate_laws.unison_spindle.reunion_clocks
python -B -m "$p.report" temp/held
python -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison_spindle/reunion_clocks
~~~
