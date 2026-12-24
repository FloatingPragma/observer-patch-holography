# Can one observer weigh a source from three loop readings?

**Home 4 on L2-6093 can hear a transfer and still miss part
of its strength.** Two legal ways of sharing the loads change
the electric response at two seams on its rings. They give
exactly the same probabilities for all four components of all
three loop reports at its next write. An electric comparison
can distinguish the alternatives.

This matters for a direct 3+1D reading. One can use the ease
of distinguishing three nearby settings as a ruler. The
[geometry calculation](POLARITY_GEOMETRY.md) gives local
three-dimensional families. Their curvature can have either
sign, or vanish, at positive uncertainty in the same transfer
energy. That excludes a specific identification of this
uncertainty with a gravitational source.

[Plan and follow-ups](POLARITY_PLAN.md) · [Eight settlements](manifest.json)
· [Checks](test_polarity.py) · [Finite implications](Polarity.lean)
· [Resolution bound](POLARITY_GEOMETRY.md#how-much-can-one-report-tell-us)

## 1 · Two legal histories through the comparison

Keep the [Loom repair](law.py), its memory and its instruments.
Use the [two matching deliveries](latency.py) to homes 0 and
79 on L1 or 0 and 319 on L2. The manifest SHA-256 is
~~~
e3258697510fb6aa50601e39b25d72e198b694b72623e49ffa0cb7fb54b80902
~~~
The measurements come from the eight fully settled histories.
An alternative continuation through a local experiment is a
calculation. Only the recorded branch has a settlement here.

Count active writes starting at 1 on each origin's journal.
The [hand calibration](MODULAR_CLOCK.md) concerns the phase
between resets. No duration is assigned to an import, a seal
or a step of the global simulation. The calculations use the
version correspondence for matching events.

On L2-6093 take home 4, its three neighbours and the initial
settings, including the first contrasts. At write 2 reverse
the comparator signs on seams 85, 89, 235, 418, 433 and 434.
Keep all other signs. Recompute every ordered appointment.
Both passes leave a double and a vacancy so write 3 exists.
Every write 2 contact tuple and comparator sign at the four
homes agrees. On the three incident rings only these gains
of the lower numbered endpoint change.

| Seam | Ends | Recorded | Alternative |
| --- | --- | ---: | ---: |
| 85 | 6 and 73 | 0 | +1 |
| 408 | 73 and 75 | 0 | −1 |

The extra split on 408 follows from the preceding transfers.
The sum of squared gains on the rings rises by two. The three
oriented sums stay at (−1, 0, 0) on corners 11, 100 and 97.
The phase proof below makes the equality of loop distributions
exact. A [second implementation](test_polarity.py) recomputes
both passes, checks all visible tuples, the electric differences
and both traces at all three corners. Another corner changes.

This example concerns the specified reports. The electrical,
hand and subsequent contact records can contain more information.
The search used the first example returned on this history
with two different gains at the realized circulations. It is
a witness, with no significance inferred from finding it.

## 2a · Predict the odd part before reading it

For a corner f write C for signed incidence and J for the vector
of lower endpoint gains. Put \(n_f=(C^T J)_f\). For a launch
at write t from 2 onward, the complex doublet detector at t+1
has mean
\[
  2w_f \exp[-i(\theta^0_f+n_f/6)],\qquad |w_f|\le 1 .
\]
The [link turn](ACTION.md) multiplies by the exponential of
one third the electric generator. The gain adds \(J_e Y\)
with central \(Y=i\,\mathrm{diag}(1/3,1/3,1/3,-1/2,-1/2)\).
It commutes through the turn. The resulting doublet phase is
\(-n_f/6\), the triplet phase \(+n_f/9\). Removing the unwrapped
central phase leaves an SU(2) trace, real and bounded by two.
The input contrasts at write 1 and earlier gains determine
that signed height w and the no-gain phase. A [masked
replay](polarity_forecast.py) removes all current gains.
No link from the simulator enters. The detector adds independent
normal errors with variance three per real component.

[Pair each ring](polarity.py) with the reversal of its signs.
Fix relative signs, outside choices and earlier inputs. The
first sign in address order sets orientation X in {−1,+1}.
Require continuation for both branches. They are equiprobable
under the calibrated independent openings. As a separate
comparison reverse just the first odd split on each ring.
Use launches from 2 with next active write at most 60. Include
zero effects and count one copy of each detector per comparison.
This pairing uses the delivered archive. A listener need not
have these calibration inputs when it first hears the report.

Rotate by the midpoint of the two predicted phases. With
\(\delta=(n_+-n_-)/12\), the real and negative imaginary
readings have means \(2w\cos\delta\) and \(2Xw\sin\delta\).
Fit the multiplier of the second prediction with known noise.
One is the law value and zero removes the effect. The score is
the log likelihood difference at one against zero, in nats.
Errors below are one conditional standard deviation. The
preceding report uses its own phase with the same weights.

| Histories and pairing | Reports | Sensitive | Multiplier | Preceding | Score |
| --- | ---: | ---: | ---: | ---: | ---: |
| L1 ring | 2,100 | 886 | 1.287 ± 0.219 | −0.247 ± 0.219 | 16.37 |
| L2 ring | 34,985 | 8,921 | 1.093 ± 0.077 | 0.090 ± 0.077 | 100.81 |
| L2 single | 9,155 | 9,155 | 1.036 ± 0.080 | 0.136 ± 0.080 | 82.85 |
| L2 ring at home 0 | 648 | 208 | 1.057 ± 0.516 | 0.101 ± 0.516 | 2.09 |
| L2 ring with absolute height below 0.25 | 4,582 | 1,079 | 0.566 ± 1.108 | 2.129 ± 1.108 | 0.05 |

On L2 rings the predicted height beats the best constant
height by 75.85 nats. The full residual upper tail is 0.284.
For reports through 24 and later the multipliers are
1.094 ± 0.092 and 1.089 ± 0.138. The later residual upper
tail is 0.0225. The subsets and both pairing rules overlap.
The near-zero heights alone give little precision.
Folding the sign into an absolute value gives 2.90 nats
against zero. Comparing that magnitude with an independent
blank gives −0.44 nats against a fair coin. The predicted
binary shift has length 1.06 in fair-coin standard errors.
The blank is the next opening average minus the preceding
closing on a distinct incident seam, divided by \(\sqrt2\).
[Score calculation](polarity_scores.py) · [All controls](polarity_scores.json)

### An independent reading of the source

Use the [electric balance](BALANCE.md) with opening averages o,
closings c, measured force channel z and signed incidence B
weighted by six over the ring size. Estimate the same transfer by
\[
 \widehat J_t=(o_{t+1}+c_t-o_t-c_{t-1})/2+Bz_t/3 .
\]
Subtract the midpoint of the paired gains and double the
difference. Project onto the signed circulation prediction or
the signed full gain difference, including downstream changes.
For aggregate projection weights W, zero at the two ends,
the variance before division by prediction power is
\[
 6\sum_t\|W_{t+1}-W_t\|^2+
 \frac{4}{9}\frac{39}{25}\sum_t\|B^T W_t\|^2 .
\]
This uses independent opening averages and closings of
variance three and force errors of variance 39/25. The
opening averages are independent of their differences.
The electric and loop tests can share errors across labels.
Do not multiply their likelihoods.

The L2 ring multipliers are **1.000 ± 0.054** for circulation
and **1.007 ± 0.035** for the whole displacement. On 235
L2 ring pairs the gains change with zero circulation change.
That is a reason to test how much of a source even an exact
local loop instrument could miss.

## 2b · Which records does the listener have?

A complete ring reversal can change a contact the listener
knows. On L2-7093, home 0, reversing ring 0 at write 2
changes the three circulations by (5, 2, 1), with squared
gain displacement eight. Hiding this choice is an instrument
control. The following tests restrict access explicitly.

**One unrevealed comparison.** Propagate the possible effects
of one sign through the remaining ordered contacts, the next
import and the following pass. Require no such path to the
listener by its next report and identical consent flags on
both passes. Keep all other signs fixed. At home 0 on L2-6093,
seam 66 at write 2 can affect corner 43 at write 3. Its first
contact copy arrives at 4. Five examples across the eight
histories affect two local corners under this restriction.
At home 31 on L1-9092, seam 53 between 14 and 32 at write 2
changes five gains and the three circulations by (−1, −1, 0).
The report is at 3, the earliest affected copy at 4 and the
source copy at 5. This screen checks contact and import paths.
Loop and electric reports can themselves carry a signal.
[Reach calculation](polarity_hidden.py) · [Cases](polarity_hidden.json)

**All unresolved comparisons at write 2.** Condition on the
first preparation calibrated from final delivery. From write 2
keep only comparator signs and full before and after load
tuples of the listener and its neighbours, available by
local version 3. Keep the fact that the next write occurs.
Set aside the hands, electrical values, triplet and write 3
contact or later disclosures. Reserve the three doublets for
prediction. This specifies a reduced question an observer
can pose on the delivered journal.

[Count every word](polarity_region.py) on the backward contact
paths of the three rings and all exposed tuples. Bind a known
sign, reject inconsistent loads, branch equally on unknown
odd splits and count the two identical even branches twice.
Merge identical remaining loads and saved gains, forgetting
a load only after its last use. Unused signs give the same
factor on every branch. The surviving multiplicities give the
joint law of the three circulations. The realized gains are
used only for checks and scores. At home 0 on L2-7093 a
[separate enumeration](test_polarity.py) of all 2,048 choices
gives the same 1,024 survivors and six triples.

Require a double and vacancy after the pass for every
compatible choice. Certify each by an exposed final load,
by total excess or deficit, or by [separation of opposite
loads](PHASE_COPIES.md#a-stronger-control-for-the-stopping-decision).
This sufficient test leaves 436 of 1,600 homes unclassified.
By version 4 an endpoint of every edge of a five- or
six-sided ring has delivered its write 2 tuple. Each such
edge has an endpoint within two steps around that ring.
The three circulations are then known in this comparison.

### How much of the source do the loops miss?

Measure kinetic spread in the [action convention](ACTION.md).
Since \(\|Y\|^2=1/6\), the conditional expected kinetic energy
above that of the mean kick on the union of the rings is
\[
 U=\sum_e\mathrm{Var}(J_e)/12 .
\]
The force and earlier inputs are fixed. This is a proposed
source statistic in kinetic units. Its value depends on what
is known. It has no physical density or duration calibration.
For a two-branch comparison of probabilities p and 1−p
it is \(p(1-p)\|J_+-J_-\|^2/12\) on the selected seams.

At each listener let m be the prior mean gain vector under
the counted law. From the delivered transfers measure
\(a=J-m\). Compare its squared length divided by 12 with
\(a^T(\widehat J-m)/12\) from the electric detector. Repeat
with m conditional on all three exact circulations. The latter
residual is invisible to both loop traces. Sum over listeners,
including repeated edges. For uncertainty combine every weight
on a given seam first, giving W. The single-launch electric
variance is \(3\|W\|^2+(39/225)\|B^T W\|^2\).

| Conditional comparison | Homes | Expected spread | Realized | Electric |
| --- | ---: | ---: | ---: | ---: |
| L1 local | 129 | 3.721 | 3.931 | 5.700 ± 1.530 |
| L1 given exact circulations | 129 | 0.165 | 0.021 | 0.101 ± 0.077 |
| L2 local | 1,035 | 31.564 | 31.307 | 28.339 ± 4.953 |
| L2 given exact circulations | 1,035 | 1.987 | 2.272 | 4.083 ± 0.871 |

On L2, 311 conditional laws allow different gains at a common
triple. In 136 the realized triple itself has alternatives.
The electric projection on this residual is 2.08 standard
errors above the realized value. This limits the quantitative
agreement. The errors condition on the gains. The expected
and realized columns also differ through random allocations.
[Forecasts](polarity_forecast.py) · [Scores](polarity_forecast.json)
· [Invisible gains](polarity_null.py) · [Alternatives](polarity_null.json)

Across the L2 local comparisons, the joint forecast scores
2.127 nats above the product of the same marginal forecasts
on the delivered circulation triples. On the noisy doublets
it scores only **0.00307 nats** above that product. Each
likelihood sums over the compatible gains before seeing the
report. These sums compare overlapping questions. They are
neither a likelihood for the whole sphere nor independent
trials. The [power bound](POLARITY_GEOMETRY.md#how-much-can-one-report-tell-us)
explains why this comparison has so little sensitivity.

### Replay five listeners

From the repository root, run
~~~
python -B -m model.candidate_laws.unison_loom.polarity_view loom-polarity.html
~~~
Open the file offline. Select a listener, read the three
forecast means and reveal the recorded traces. The orange
row identifies the triple recovered by later delivery.
[Reader](polarity_view.py) · [All counts and selected joint tables](polarity_region.json)
· [Ruler and gravity test](POLARITY_GEOMETRY.md)
