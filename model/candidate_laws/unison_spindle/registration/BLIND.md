# Can an observer predict a charged hand without knowing the free turns?

**The transported hand's reset count predicts fresh charged
signs better than the receiving home's wait.** The receivers
learn both angles on unit-load arrivals. This result uses
Unison Spindle and the matched Loom control. The final law
has not been found. The data are local signs and the settings
needed to predict them. Each settlement supplies a complete copy
to receivers 0 and 319. Count each answer once.

[Design](DESIGN.md) · [Fit](calibrate.py) · [Learned phases](learned.json)
· [Collider runs](fresh.py) · [Predictions](predict.py)

## 2a · A clock built from the readings

Take the 146 [calibration settlements](README.md#which-readings-are-shared)
through label 48 or settlement. Use exchanged hands ending at
unit load. This selection can include outgoing cancellation events.
Keep the recorded openings, transfer rule, port action, preparation
and binary analyser calibration. Withhold both free clock angles.
Use no physical time conversion or known particle mass.

For a hand one label past reset, multiply the three port pulses and
recorded transfers in the order of its path. This gives three complex
amplitudes \(a,b,c\). With \(z=e^{-ix}\) and \(w=e^{-iy}\)
for the two unknown rotations the plus probability is

\[
 |a+bz+cw|^2
 =|a|^2+|b|^2+|c|^2+
 2\Re(\bar a b z+\bar a c w+\bar c b z\bar w).
\]

Subtract the first three terms from the plus indicator. Regress on
the six real columns of this expression, treating the coefficients
of \(z,w,z\bar w\) independently. This [design](calibrate.py) has
rank six and condition number 4.27 on 49,639 signs per law.
For coefficient \(j\) in the unweighted fit the squared norm of
its weights is \([(X^\top X)^{-1}]_{jj}\). Under the independent
binary calibration, multiply its square root by
\(\sqrt{\log(12/0.001)/2}\) for a simultaneous Hoeffding half-width
over all six coordinates. Enclose each rectangle in a disk. When
the disk misses zero its tangent rays give the angular bounds.
Take angles modulo \(2\pi\).

Test each fitted pair in two ways. Use its angles directly.
Also use it to start a local likelihood fit to all 169,040
unit-load arrivals through label 48. This second fit assumes
constant phases across different reset ages. The two fits make
different predictions. Both remain frozen during validation.

## Tests on a different set of charged arrivals

Use L2 seeds 426093 through 473093 by thousands. The standalone
Collider runs both laws, writes the active histories and local
seals, and checks a second replay of each law. Compare both
deliveries and the entire repair and field records across laws.
Read the charged answers only after constructing their paths.
Use each exchanged arrival with a vacancy or double through label
48 or settlement.

For a reset age \(k\), the forecast is the squared modulus of
the measured triplet polynomial evaluated at \(z\) plus the
doublet coefficient times \(w^k\), with the sum taken before
squaring. Use probabilities clipped to
\([10^{-12},1-10^{-12}]\). Compare log likelihoods on exactly
the same answers. A log advantage above \(\log 1000\) rejects
a specified rival at risk 0.001 by the likelihood ratio bound.
The waiting-time rival replaces \(k\) in the doublet alone with
the time since the receiving home's own reset, in local labels.

A separate test can reject the learned forecast itself. Give
the 24 nearby fixed settings in the [design](DESIGN.md) equal
weight. Compare the mixture of their **joint** likelihoods to
the learned forecast. The cutoff is the same. Each comparison
has its own risk. Several use the same signs.

For the separate low-angle test leave the doublet phase free
per sign. Use the learned forecast in the numerator of the
[interval test](SEALS.md#why-the-likelihood-test-covers-all-owners-phases).
At the active detector the two triplet components add coherently.
The alternatives require the measured pulse and transfer calibration.

## Forecasts recorded before the fresh run

The [frozen inputs](learned.json) and tests are at commit
`ed2f5d010828340d0e29a2264eeb4e2cde0427c5`. The first
two columns are the two angles from one-label intervals. The
following two use all calibration ages. Angles are in radians
per active label, modulo a turn.

| Law | Low, one label | High, one label | Low, all ages | High, all ages |
|---|---:|---:|---:|---:|
| Spindle | 0.51012 | 1.39516 | 0.52229 | 1.37045 |
| Loom | 0.07294 | 0.56702 | −0.00056 | 0.52359 |

The Spindle one-label angular half-widths are at most 0.313,
0.183 and 0.101 radians for the two phases and their cross
term. The three unconstrained moduli are 1.0025, 1.0387
and 0.9970. The independent cross term differs from the
product estimate by 0.0699 or less in the complex plane.
The one-label estimates test what the signs can resolve
before using a common turn to predict longer intervals.

### Which clock do the charged arrivals follow?

The [test records](predictions.json) contain 33,233 charged
arrivals per law. These include 16,034 vacancies and 17,199
doubles. Both receivers verify every settlement. The table
gives log advantages on Spindle for the all-age fit. Each
column names the change to the forecast.

| Group | Signs | Stop low | Stop high | Use Loom | Use receiver wait |
|---|---:|---:|---:|---:|---:|
| All | 33,233 | 923.19 | 7,189.88 | 1,484.83 | 5,762.41 |
| Vacancy | 16,034 | 477.38 | 3,443.66 | 655.88 | 2,741.61 |
| Double | 17,199 | 445.82 | 3,746.22 | 828.94 | 3,020.80 |
| First label | 2,547 | 70.19 | 544.59 | 107.29 | 0 |
| More than one label | 4,510 | 295.64 | 1,476.48 | 505.96 | 667.67 |
| Multiple exchanges | 12,710 | 337.67 | 2,398.11 | 501.21 | 2,226.06 |

The first label ties the two counts by construction. The
22,379 unequal counts give the entire 5,762.41 advantage.
The one-label fit alone gives 5,806.54 against the receiver
wait and 1,022.15 against stopping the low turn. On Loom
the corresponding tests against stopping the low turn give
0.01 for the all-age fit and 5.70 for the one-label fit.
Both are inconclusive at the chosen cutoff.

For the Spindle all-age fit the total number of plus signs
exceeds its predicted mean by 34.59, with predicted standard
deviation 68.63. The sum of squared errors is 4,715.20 against
an expectation of 4,710.42. The mixture of nearby angles scores
−0.71 against that forecast and 1.27 against the one-label fit.
Neither test rejects. This is a check against the stated
alternatives only. The table's overlapping groups reuse signs.

With **every doublet phase left free**, the all-age forecast
gives log 24.10 against no active triplet turn on Spindle.
The low-angle set is 0.1687–0.7762 radians modulo a turn.
On Loom the corresponding test leaves zero in its set.

The [independent replay](replay.py) forms five-component vectors
and applies both learned rotations directly. It identifies
exchanges from the opposite transaction words, uses the earliest
legal service order and evolves the link with the native step.
Across the four forecasts the largest [probability difference](replay.json)
from the polynomial reader is below \(3.22\,10^{-10}\).

## Could a different calibration of the receiver explain the signs?

Testing the learned rotations at the receiver's wait leaves
open whether a different pair of rotations would work there.
Allow every waiting count its own triplet rate and **any**
total doublet phase. The rates and phases may differ again
by charge, number of exchanges and analyser parity. In one
test even the local report label gets its own calibration.
A separate comparison groups by wait and exact receiving
home. In all cases a group uses the same calibration across
settlements. Keep the recorded port and transfer actions,
reset and analyser. These hypotheses still carry the triplet
along its recorded path.

Use [a separate test](receiver.py) fixed at `de3c22fee`
before making the 48 further paired preparations. Earlier
exploration on the 33,233 signs informed the
[design](DESIGN.md#can-an-arbitrary-calibration-of-the-receiving-station-imitate-transport).
Each home, 0 or 319, can recover the same settings, firing
masks and signs. Use all exchanged arrivals retaining charge
through report 48 or settlement. Pool their readings once.

### Remove all the allowed rotations at once

In a group with angles \(x,z\), write the predicted plus
probability on row \(i\) as

\[
 p_i=\left|\sum_{j=0}^k a_{ij}e^{-ijx}
             +c_i e^{-iz}\right|^2.
\]

Pad coefficients with zeros up to the largest age in the
group. Subtract \(B_i=\sum_j|a_{ij}|^2+|c_i|^2\).
The remaining terms are real parts of columns times
unit phases common to the group. The columns are

\[
 2\sum_{j\ge h}\overline{a_{ij}}a_{i,j-h}\quad(h>0),
 \qquad 2\overline{a_{ij}}c_i\quad(j\ge0).
\]

Project the frozen incoming forecast minus \(B\) off the real
and imaginary parts of those columns within each group. Join
the residuals and normalize the whole vector \(w\) to length
one. With no remaining direction keep the alternative. Allow
for an imperfect projection. With \(Z\) the complex columns,
sum \(\epsilon=\sum_{g,j}|w_g^\top Z_{gj}|\). Every allowed
calibration satisfies \(w^\top(p-B)\le\epsilon\) by the triangle
inequality, even after mixing such calibrations.

For the plus indicators \(Y\), take
\(S=w^\top(Y-B)-\epsilon\). Conditional on the settings,
the independent binary calibration gives
\(\Pr(S>t)\le\exp(-2t^2)\) for \(t>0\) under this alternative.
The columns and weights use no test answers. Take
\(t=\sqrt{\log(10000)/2}\) and add a numerical margin of
\(10^{-6}\). This costs 0.001 across five comparisons on
each of two laws. For the reverse check, group by incoming
age, charge, exchanges and parity. Aim that contrast at
the receiving wait instead.

The same bound measures the discrepancy. If the true vector
of plus probabilities is \(P\), then except at the same
risk, \(w^\top(Y-P)\le t\). Every allowed \(p\) must then
satisfy \(\|P-p\|_2\ge S-t\) by Cauchy–Schwarz. Dividing a
positive lower bound by the square root of the sign count
gives a lower bound on root mean square probability error.

### Which explanations survive?

Both receivers recover [32,208 charged signs per law](receiver.json).
The cutoff is 2.146 rounded up. Higher scores challenge
the listed model.

| Calibration shared within | Groups | Spindle | Loom |
|---|---:|---:|---:|
| Receiving wait | 48 | 7.307 | 3.055 |
| Wait, charge, crossings and parity | 849 | 5.792 | 2.773 |
| Same four and local report label | 8,387 | 1.917 | 0.768 |
| Wait and receiving home | 7,054 | 1.512 | −0.046 |
| Incoming age, charge, crossings and parity | 102 | −0.129 | −0.423 |

**Even with 849 separate calibrations, the receiving wait
leaves a detectable discrepancy.** On Spindle its root mean
square error in plus probability is at least 0.0203. On Loom
the lower bound is 0.0034. The reverse check leaves the
incoming calibration possible. The two finer receiver models
also survive. Allowing thousands of groups leaves less power
to detect a difference. Survival supplies no fitted explanation.

As a check, evaluate the probabilities directly on a grid
of \(2k+1\) triplet phases for maximum age \(k\) and three
doublet phases. Their average gives the diagonal power, and
the centred grid spans all the products by finite Fourier
inversion. A [second projection](test_receiver.py) on this
grid agrees with all ten scores within \(4\,10^{-12}\)
on the archive platform, including the small allowance for
leakage in the original comparison.

This result concerns what phase information survives a
transfer. It does not show uninterrupted survival of the
same hand across resets. Both laws reject the two coarser
receiver models, so those rejections alone cannot identify
the extra Spindle turn.

## Can either angle differ between charge sectors?

Use the separate [two-angle test](split.py) in each of the
three groups in the validation sample. It allows unrelated
constant angles for the unit loads, vacancies and doubles.
For each class build a bank of projections \(w\) on the
signs. Start with the six one-label regressions above. Add
the phase-dependent part of the predicted probability, both
angle derivatives, their sum and their difference at the
frozen fit. Repeat those five projections on ages 1, 2–4,
5–12 and 13–48. Normalize nonvanishing rows to unit length.
Every direction depends only on the settings and prior fit.

Write \(Y_i\) for the plus indicator, \(p_i(x,y)\) for its
tested probability and \(J\) for the number of projections.
Under the conditional binary law the simultaneous bounds

\[
 \left|\sum_i w_i(p_i(x,y)-Y_i)\right|
 \le\sqrt{\log(2J/0.001)/2}
\]

hold with risk at most 0.001 by Hoeffding and the union
bound. They need no independence between projections. Each
sum is a trigonometric polynomial, the real part of

\[
 \sum_{j,k} C_{jk}\exp(i j x-i k y).
\]

Here the first index comes from triplet interference and
the second is zero or the hand's age. Start with the full
two-angle square. Bisect each coordinate twelve times.
At a cell centre evaluate the sum \(F\) and its two
derivatives. For a half-width \(r\) a bound on variation is

\[
 r(|F_x|+|F_y|)+\tfrac12 r^2\sum_{j,k}|C_{jk}|(j+k)^2 .
\]

This follows by bounding the second derivative on the
segment to any point in the cell. Discard a cell only if a
contrast fails even after this allowance and numerical
padding of \(10^{-7}\). Project the retained boxes onto
each coordinate relative to the prior estimate, keeping
both sides of zero. Taking the hull can include gaps.
Subtract the outer intervals in these charts modulo a turn.
Each comparison of two groups costs at most 0.002.

### How large a difference remains possible?

The [angle sets](split.json) on the 48 Spindle settlements
admit a **single common pair**. As a witness, the frozen
all-age fit uses at most 20.3%, 27.9% and 35.1% of the
allowed contrast magnitude on unit loads, vacancies and
doubles respectively. The matched Loom fit stays below
42.8% in each corresponding group.

| Spindle reading | Signs | Low angle | High angle |
|---|---:|---:|---:|
| Unit load | 55,572 | 0.4632–0.5845 | 1.3345–1.4113 |
| Vacancy | 16,034 | 0.0782–0.8299 | 1.0829–1.5524 |
| Double | 17,199 | 0.2331–0.8775 | 1.2225–1.6000 |

For a double minus a vacancy the outer bounds run from
−0.597 to +0.800 radians on the low angle and −0.330 to
+0.517 on the high angle, rounded outward. A residual
turn inside these limits may remain unresolved. The
calculation describes the specified two-angle response.

## Does a crossing add a turn?

Homes 0 and 319 can distinguish reports since reset from
the number of exchanges. The [same charged records](crossing.json)
include 17,767 hands with one report and one exchange, 5,858
with one report and two exchanges, and 2,364 with two reports
and one exchange. A transfer triggers a read at the end of
the report. All the exchanges on a path occur in its final
report. Each charge group contains all three examples.

The [comparison](crossing.py) keeps all 33,233 signs. On a
path with \(k\) reports and \(m\) exchanges, replace the
doublet term by \(c\exp[-i(ky+mh)]\). Its scalar turn commutes
with the port and link actions. Give each trial its own triplet
angle \(x\), doublet angle \(y\) and angle \(h\) per exchange.
Each is constant across the tested group. The triplet keeps
its order of rotations. A change in the analyser reference
proportional to \(m\) can exactly imitate \(h\). This test
requires the recorded analyser calibration.

| Group | Spindle, radians per exchange | Loom, radians per exchange |
|---|---:|---:|
| All retained charges | −0.099 to +0.086 | −0.123 to +0.074 |
| Vacancy | −0.086 to +0.135 | −0.148 to +0.172 |
| Double | −0.185 to +0.111 | −0.172 to +0.086 |

These are outer intervals modulo a turn. A separate test
of the frozen pair against a mixture of seven shifts gives
log −3.82 on Spindle and −6.24 on Loom for all charges.
Use equal weights for the full likelihoods with \(h\) equal
to either sign of 0.02, 0.08 and 0.32 radians, or to \(\pi\).
Neither comparison rejects zero at risk 0.001. Here the two
rates stay at their learned values. This follow-up uses the
same answers as the two-angle test.

### Why the outer intervals cover the three angles

For each sign let \(v\) be the probability of the recorded
outcome under the frozen all-age forecast and \(u\) its
probability under a trial triple. At the true triple the
product of \(v/u\) has expectation at most one under the
independent binary calibration, conditional on the paths.
Reject a triple when the joint log ratio exceeds \(\log 1000\).
Only the true triple needs coverage. Each group costs at
most 0.001. This test alone always retains the numerator.

To bound the log ratio throughout a cube, write
\(r=(u-v)/v\). For \(u>0\),

\[
 \log(v/u)=-r+r^2\int_0^1\frac{t}{1+tr}\,dt
 \ \ge\ -r+(u-v)^2
 \frac{(1-v)/v+\log v}{(1-v)^2}.
\]

Replace \(r\) in the denominator by its upper bound \(1/v-1\).
For \(v\) close to one the code uses the weaker coefficient
\(1/(2v)\), since the integrand is at least \(vt\).
Zero trial probability gives infinite log ratio.

The right side sums to a trigonometric polynomial. Group by
\((k,m)\), expand the plus probability minus its forecast in
complex exponentials and reverse its sign for a minus. Multiply
the expansions to get the square. For coefficients \(C_f\)
and integer frequency vectors \(f\), the drop from the value
at the centre of a cube of half-width \(b\) is at most

\[
 b\|\nabla F\|_1+\tfrac12 b^2\sum_f |C_f|\,\|f\|_1^2 .
\]

Start with a full period about the learned pair and zero
crossing phase. Bisect all three axes nine times. Keep any
cube whose lower bound misses the cutoff or clears it by
at most \(10^{-6}\). Report the hull of the survivors.
These are numerical bounds. The [checks](test_crossing.py)
compare the polynomial with direct probabilities, include a
minimum across the cut of the angular chart and rotate the
hand at each actual exchange in a [second calculation](replay.py).

## 2b · What can the receivers claim?

The phase calibration learned on unit-load arrivals predicts
sign probabilities on transported charges in fresh records.
The observations distinguish the transported reset count from
the receiving wait. They leave the number of whole turns and
the conversion to a physical path duration open. The common
hand law explains the charged readings. A species-specific
rest frequency requires an additional reproducible response.
Neither charge sign alone establishes an electron.

An arbitrary phase multiplying **all five components** on
each exchange is invisible here. The subsequent linear
operations carry that factor along the same path. The
analyser squares the modulus, and the reset prepares the
same hand on either answer. By induction the joint law of
the signs is unchanged. The other records do not depend on
the hand. This argument uses a single route per hand.
Interference between alternative paths could change the
conclusion. A bound on the relative doublet phase places
no bound on such a common phase.

## Reproduce

Use the [calibration archive](README.md#reproduce) for the fit.
Use the separate standalone Large Defect Collider checkout at
`5e1371f8276a9b01989c3dbc855c178da660f31d` for the
validation runs. The SHA-256 digests of the fresh manifests are

* Spindle `3d0d6611e6936141ac9fa65a62fd4ad0fd46003d53d4e45bb3b2a0484e9615e9`
* Loom `d59ea125065c284a629c9bc0faecdc261ccfb0e2d9f1b1b8d7c80d6dd81e4439`

The script generates both archives in a fresh directory.
The Collider verifies each of the 96 replays byte for byte.
The readings use the frozen learned angles. Compare newly
computed scores with the deposit, allowing numerical roundoff.

~~~sh
p=model.candidate_laws.unison_spindle.registration
python -B -m "$p.calibrate" temp/native
python -B -m "$p.fresh" temp/validation "$STANDALONE"
python -B -m "$p.predict" temp/validation
python -B -m "$p.replay" temp/validation
python -B -m "$p.split" temp/validation
python -B -m "$p.crossing" temp/validation
~~~

For the further receiver comparison use the same standalone
revision on L2 seeds 474093 through 521093 in steps of 1,000.
Both manifest digests are checked before reading the signs.

* Spindle `42742fb086bf672daaa0dca8c1e9354fa06b27819c427a64597d7dc18db84deb`
* Loom `e2702e11ad55d955aca92e5dc89fb786fb572c866fc7b2702f36689c379df67e`

~~~sh
python -B -m "$p.fresh" temp/receivers "$STANDALONE" --receiver
python -B -m "$p.receiver" temp/receivers
python -B -m "$p.test_receiver" temp/receivers
python -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison_spindle/registration/test_receiver.py
~~~
