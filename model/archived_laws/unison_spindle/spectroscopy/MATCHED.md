# Can late observers compare a clock with the electric response?

**Homes 0 and 319 can compare three parts of every settled
history.** They can test whether the same hand turn and
electric gain account for each part. Local labels order
the observations. The tests assign no common start time
or duration to the histories. The final law has not been found.

[Design](DESIGN.md) · [Electric reader](matched.py)
· [Electric bounds](matched.json) · [Controls](test_matched.py)
· [Transport reader](carrier.py) · [Hand bounds](carrier.json)

## 2a · Match the observations before comparing them

Use the [same preparations, addresses and digests](README.md#reproduce-the-comparisons)
as the field comparison. Keep the 48 paired histories and
the additional 24 Spindle histories separate. Spindle and
Loom have identical electric readings on the paired starts.
Count those once and keep the sign streams separate.

In each history with \(N\) active reports take three blocks
of length \(n=\lfloor N/3\rfloor\). Start at offsets 0,
\(\lfloor(N-n)/2\rfloor\) and \(N-n\). These blocks have
equal length **within** a history. A longer history still
supplies more data. The first group gives 1,209 reports per
block and skips 47 reports between blocks. The second gives
691 and skips 30. Even the shortest preparation contributes
to all three comparisons. This follow-up reuses the data
already opened for the field test.

### Electric readings on all 480 contacts

Measure two gains. A transfer \(f\) and the true value \(z\)
of the loop meter give the closing minus opening electric mean

\[
 \Delta P = a f - b B z.
\]

Use the [delivered orientations](../../unison_loom/balance.py).
The column of \(B\) for a ring of length \(m\) is its signed
incidence times \(6/(3m)\). The factor \(1/3\) sets the reference
for the gain. No chart eigenvalue, clock frequency or calculated
polarization enters. Both native multipliers are one.

For the combined reading use the first opening and the last
closing of the block. At interior boundaries average the
closing and next opening. In units of the calibrated variance
3 these estimates have independent errors of variance
\(1,1/2,\ldots,1/2,1\). Take differences with matrix \(D\)
and diagonalize \(D\operatorname{diag}(1,1/2,\ldots,1)D^\top\).
Apply the same time rotation to the transfers and loop readings.
Give \(a\) one unknown value per preparation and block.
As a control subtract the two readings of each report directly,
with variance 6. This allows a different \(a\) on every report.

These statements condition on the opening contrasts and transfers.
In the [unmodified law](../../unison_loom/law.py) the independent
Gaussian opening errors have a mean and a difference that are
independent. Only the difference enters the control. Selection of
the blocks by the stopping word therefore leaves the mean errors
untouched under this calibration.

### Remove the transfer strength

Resolve the contact directions with a singular value decomposition
of \(B\). There are 161 loop directions and 319 perpendicular
directions. In a temporal row with variance multiplier \(v\),
whiten the negative electric difference and the transfer by
\(\sqrt{3v}\), calling the results \(Y,F\). Whiten the loop
reading by \(\sqrt{3\alpha}\), where \(\alpha=13/25\), giving
\(X\). The left and right singular coordinates pair as

\[
 \mathbb E Y_j = -a F_j + b s_j \mathbb E X_j,\qquad
 s_j = \sigma_j(B)\sqrt{\alpha/v}.
\]

Set \(X_j=s_j=0\) in the perpendicular directions.
Those electric readings alone estimate a common \(a\) by
\(-\sum FY/\sum F^2\), with standard error \(1/\sqrt{\sum F^2}\).

At each trial \(b\), form \(R=Y-bsX\) and \(T=X+bsY\)
coordinate by coordinate. In each temporal row project
\(s T/(1+s^2)^2\) orthogonally off the full vector \(F\).
Leave it unchanged when \(F=0\). Call the result \(W\).
All the \(R\) errors are independent of \(W\) by zero
Gaussian covariance. The numerator below has zero conditional
mean since \(W^\top F=0\) on each row. Thus

\[
 Z(b)=\frac{\sum W_j R_j}{\sqrt{\sum W_j^2(1+b^2 s_j^2)}}
\]

is standard normal. The projection preserves linear dependence
of \(W\) on \(b\). The [quartic test](README.md#the-electric-test-without-the-polarization-drive)
therefore covers the continuous interval \(0\le b\le2\).
Use the same two-sided cutoff 3.45243 (rounded) for 18 tests,
with simultaneous risk at most 0.01 for this table.

| Histories | Block | Combined \(b\) | Direct \(b\) | Transfer \(a\) |
|---|---|---:|---:|---:|
| 48 | First | 0.972–1.025 | 0.927–1.054 | 0.953–1.017 |
| 48 | Middle | 0.969–1.037 | 0.883–1.062 | 0.969–1.066 |
| 48 | Last | 0.966–1.041 | 0.910–1.113 | 0.938–1.052 |
| 24 | First | 0.968–1.039 | 0.887–1.062 | 0.964–1.051 |
| 24 | Middle | 0.971–1.062 | 0.881–1.129 | 0.939–1.075 |
| 24 | Last | 0.975–1.075 | 0.888–1.182 | 0.928–1.083 |

Every interval includes one. Even the direct check gives
\(Z(0)>24\) in every block. The combined last gain divided
by the first lies in 0.9437–1.0698 and 0.9388–1.1094 respectively.
The independent transfer comparison assumes one common gain
in that column only. The loop result permits the stated changes
of transfer strength.

### Which hand moves with the transfer?

Reconstruct each hand's path from the opening differences,
appointments and transfers. Recalculate the link only from
the [disclosed controls](drive.py) using the [Collider arithmetic](drive.mjs).
The calculation sends no sign, seed or electric answer to
the link reader. Its law and arithmetic are calibration inputs.
All required packets are available to both homes after delivery.

Keep signs at homes involved in an exchange. Require the whole
path from reset or preparation to arrival to fit in the block
and the age to be at most 48. A hand that enters a block with
unknown history contributes only after reset. Every exchange
triggers a sign. Carry the pulse polynomial through each
appointment and store its receiving address before opening
the answers. The [independent early reader](../clock.py)
agrees within \(3.2\,10^{-12}\) per coefficient through report 24.

Use the [calibrated hand test](../clock_drift/README.md)
on the principal interval from zero to one full turn. It
assumes a common triplet angle \(x\) in each block with
doublet angle \((3+\sqrt5)x/2\) on Spindle. Loom has only
a doublet turn. The nominal value \(\pi/6\) supplies the
likelihood numerator. To challenge that value itself compare
the equal mixture of the 24 [nearby angle pairs](../registration/predict.py)
to the nominal likelihood. Also repeat the
[free phase test](../registration/BLIND.md#tests-on-a-different-set-of-charged-arrivals)
with the doublet phase allowed to vary independently for
each sign. Use risk 0.001 per comparison under the independent
binary calibration. These bounds retain the supplied pulses,
links and analyser. They have no joint guarantee across
exploratory choices.

### Does the hand keep turning late in the history?

| Histories | Block | Outside | Too old | Used | Calibrated angle | Free doublet, triplet angle |
|---|---|---:|---:|---:|---:|---:|
| 48 | First | 0 | 89 | 60,874 | 0.5193–0.5260 | 0.4509–0.5952 |
| 48 | Middle | 7,871 | 32 | 20,112 | 0.5161–0.5279 | 0.3620–0.6474 |
| 48 | Last | 6,618 | 24 | 14,637 | 0.5174–0.5300 | 0.3681–0.7701 |
| 24 | First | 0 | 161 | 30,942 | 0.5161–0.5261 | 0.4325–0.6106 |
| 24 | Middle | 4,034 | 56 | 10,344 | 0.5155–0.5304 | 0.2607–0.6505 |
| 24 | Last | 3,420 | 57 | 7,688 | 0.5085–0.5318 | 0.1503–0.7824 |

Angles are radians per active report. Outside means the
path started before the block. The age cut applies after
this check. A reset on the boundary prepares a complete
path. An initial count that required a reset strictly
inside the middle and last blocks lost 3,382 readings.
Including them raises 141,215 to 144,597. Both counts
exclude a stopped triplet in all six Spindle comparisons
with free doublet phase. The [boundary test](test_matched.py)
compares whole-history paths against the window reader.

With the corrected count the smallest log evidence against
stopping is 21.44, above \(\log 1000\). The matched Loom
signs permit zero in every block. The nearby mixture never
gains more than 0.20 log units on either law. The precise
angles in the calibrated column require the two rates to
remain in the supplied ratio. Even under that calibration
an interval on the first turn leaves extra turns open.

## 2b · Compare the readings without a cosmological clock

Take \(r=x/b\) on Spindle. Here \(b=1\) means a kick
of \(1/3\) in the [earlier notation](../clock_drift/README.md).
The constant factor cancels between blocks. Divide the
lower angle by the upper combined gain and vice versa,
using the unrounded bounds. The table gives outer bounds
on \(r_\mathrm{last}/r_\mathrm{first}\) and the finite
contrast \(r_\mathrm{last}-2r_\mathrm{middle}+r_\mathrm{first}\).

| Histories | Clock calibration | Last / first | Finite contrast |
|---|---|---:|---:|
| 48 | Supplied ratio | 0.9196–1.0814 | −0.0851–0.0926 |
| 24 | Supplied ratio | 0.8713–1.0972 | −0.1215–0.1171 |
| 48 | Free second phase | 0.5782–1.8093 | −0.5418–0.7097 |
| 24 | Free second phase | 0.2219–1.9263 | −0.7824–0.9413 |

For either clock calibration the six Spindle intervals
and the electric table together cost at most 0.016 by the
union bound on this fixed comparison. The observations
permit one constant pair throughout. A ten percent increase
in this instrument ratio fails on the 48 histories with
the supplied calibration.

Check a specific ten percent increase. Keep the electric
gain at one, the first two angles at their nominal values
and increase the last triplet angle to \(1.1\pi/6\).
Under the supplied ratio the nominal prediction beats
this alternative by 232.57 and 120.00 log units. With
independent doublet phases project each nominal probability
onto the range between squared difference and squared sum
of the two component lengths. Each projection is attainable
by choosing the relative phase before reading the answer.
The same advantages fall to 1.55 and −0.05, below
\(\log 1000\). The two tests now admit this increase.

The moving hand uses the law's
link calibration, including its specified drift and kick.
These are tests of two readings on one process. Changing
one reader's parameter does not evolve a different law.

The contrast has no units of acceleration. The histories
have different lengths and the spacing between their
block centres has no independent duration calibration.
Even a resolved ratio change would require a
[stable relative gain](../clock_drift/ClockDrift.lean)
and an independent signal range to measure expansion.
A late receiver would need a repeatable emission standard
and a measured change in the received period or spacing.
A microwave spectrum needs a calibrated sky reader and a
prediction for its measured correlations. Counting newly
available origins supplies neither test.

### How much freedom in the second clock does that require?

The following checks use the same last blocks. Fix \(x\) to
0.9, 1 or 1.1 times \(\pi/6\). Allow the second clock an
unknown rate \(y\) across all hands of a group. Then relax
that rule further to one unrelated phase at every reset age,
shared across hands of that age. The test statistic is the
nominal log likelihood minus the **largest** alternative log
likelihood. Maximizing the denominator can only reduce the
ratio against any one true alternative. Keep the threshold
\(\log 1000=6.90775\ldots\) per specified test.

For each answer its probability takes the form
\(p_i(y)=a_i+\Re(c_i e^{-ik_i y})\), where \(k_i\) is its age.
With separate phases group by age and use exponent one in
each group. The [reader](response.py) bisects a full turn.
On an interval of radius \(r\) around \(y_0\) put

\[
 u_i=p_i(y_0)+r^2 k_i^2|c_i|/2+10^{-11}.
\]

Taylor's bound on the probability and the tangent bound
on its logarithm give the upper log likelihood
\(\sum_i\log u_i+r|\sum_i p'_i(y_0)/u_i|\).
Keep intervals whose upper bound reaches the best evaluated
centre, with \(10^{-12}\) subtracted from each centre
probability before taking logs. Drop a centre from the lower
bound if this would give a nonpositive argument. Stop at
depth 20 or log width below 0.0001 per search. These are
floating point bounds. Direct searches of the squared
amplitudes with local refinement give values inside all
twelve [intervals](carrier.json).

| Last block | Rate of first hand | Common second rate | Separate phase by age |
|---|---:|---:|---:|
| 48 histories | 90% | 7.61 | −26.15 |
| 48 histories | 100% | −0.02 | −33.21 |
| 48 histories | 110% | 7.81 | −25.56 |
| 24 histories | 90% | −0.71 | −23.39 |
| 24 histories | 100% | −0.57 | −23.77 |
| 24 histories | 110% | 5.23 | −18.49 |

The first sample excludes both changes with a common second
rate. The additional sample alone excludes neither.
Multiplying the two likelihood ratios allows a different
common rate in each sample. Under independent preparations
the 110% comparison then exceeds 13.04 log units. The 90%
comparison lies between 6.8999 and 6.9001, just below the
cut. With a phase per age neither change is excluded. Negative
values here allow many fitted phases. They give no independent
evidence for the more flexible instrument. This follow-up
tests specific changes on previously examined data.

## Replay

First generate both [sets of records](README.md#reproduce-the-comparisons).
From the same directory run

~~~sh
p=model.candidate_laws.unison_spindle.spectroscopy
python -B -m "$p.matched" temp/spectra temp/gap
python -B -m "$p.carrier" temp/spectra temp/gap "$STANDALONE"
~~~
