# Can two hands compare a wait if the detector drifts?

**Homes 0 and 319 can recover a difference even when each
exchange has its own unknown phase.** With Unison Spindle,
when the unit hand waits one report and the charged hand
leaves immediately, their phases separate. The difference
changes by at least 0.147 radians from the case where
neither waits. This uses a common response across the two
signs of charge. When both wait, the readings allow equal
turns. The matched Loom control leaves the first comparison
open with an unknown triplet rate. The final law has not
been found.

[Design](DESIGN.md#does-a-hold-add-more-phase-to-a-charged-hand-than-to-its-partner)
· [Paired records](counterflow.py) · [Uncertain clock rates](paired_phase.json)
· [Detector drift](drift.json) · [Both changes](unknown_turn.json)
· [Checks](test_counterflow.py)

## 2a · Two readings at one appointment

Each home can read the same two answers after delivery.
On a retained [charged crossing](HOLD.md) require the other
hand to move in the opposite direction at the same appointment.
It must start and finish that report at unit load. Each hand
moves once. Each leaves either immediately after reset or
after one quiet report. The initial preparation also counts
as a reset. The count of reports since the receiver last reset its hand
can be read from the hand sent in the opposite direction.
For example, if the unit hand waits alone, the charged hand
arrives at a home that waited. The two versions of timekeeping
then give different predictions.

Use 242 settled L2 histories per law through local report 48
or settlement. These are follow-ups on the same archives.
From 102,492 single arrivals retaining a charge, remove
2,022 longer waits and 14,566 ambiguous meetings. Of the
85,904 left, 9,158 lack the single reciprocal unit arrival,
489 have a returning hand that changed load and 41,346
have a longer wait on the return side. Retain 34,911 pairs.
Count each sign once. This tracks a reset and the operations
on a hand. A unit need have no persistent material identity.

| Quiet reports, charged then unit | Vacancy | Double | Both |
|---|---:|---:|---:|
| 00 | 12,314 | 12,440 | 24,754 |
| 01 | 3,801 | 3,598 | 7,399 |
| 10 | 201 | 207 | 408 |
| 11 | 1,163 | 1,187 | 2,350 |

The path reader checks the charged path backwards. A second
reader uses the [native step](../clock.py) and the [order of
the local appointments](../clock_trial.py). It checks both
origins, resets, loads at arrival, waits, contact counts
and sign addresses. With a common triplet rate the two
amplitude calculations agree within \(2.2\,10^{-10}\)
per coefficient.

### Where the predicted signs come from

Use the [six-column fit](BLIND.md) on 7,460 unit arrivals
one report after reset with at least two crossings. The
training signs are disjoint from all paired signs. The
learned triplet and doublet angles in radians are 0.4693
and 1.3137 for Spindle, −0.0015 and 0.4664 for Loom,
modulo a turn. These fix a forecast. The comparisons below
allow uncertainty in different parts of the instrument.
The risks condition on the settings, resets and independent
binary answers given the stated phases. They apply separately
to each specified table. The overlapping analyses have no
joint selection guarantee.

Keep the pulses, the order of the links, the reset and
the analyser. Change only the count multiplying the doublet
angle in the fixed forecast. Using the incoming count
instead of the receiving station's count gains 3,432.14
in log likelihood on Spindle and 456.87 on Loom.
Each exceeds \(\log 1000\). For each fixed alternative, the
likelihood of another fixed prediction divided by its own
has expectation at most one under that alternative.

A second check adds a turn only to held charged hands.
Mix the whole-sample likelihoods for changes of ±0.08,
±0.32, ±1 and π with equal weights. The mixture gains
−1.66 on Spindle and 0.20 on Loom over the fixed forecast.
**The fit can fail.** On the two standalone collections
alone, refitting on 2,967 training signs gives Spindle
angles 0.6719 and 1.3233. There the mixture gains 8.67,
above \(\log 1000\). The fit changes when the calibration
sample changes. This failure cannot establish a charge
effect with the ordinary angles free.

## Which hand carries the turn?

First let the phases be constant within each direction
and pair of waits. Write \(Z_s(i,j)\) for the total doublet
phase on side \(s\) with incoming wait \(i\) and receiving
wait \(j\). The triplet angle on transfer is free in
each group. The triplet angle on a quiet report can differ
again. Compare \(Z_s(1,j)-Z_s(0,j)\). These outer intervals
are in radians modulo a turn. In the first column the
unit hand waits in both preparations. In the second the
charged hand leaves immediately in both.

| Group | Charged, receiver waited | Unit, receiver immediate |
|---|---:|---:|
| Spindle, both charges | 0.700 to 2.014 | 0.945 to 1.731 |
| Spindle, vacancy | 0.209 to 2.259 | 0.798 to 1.842 |
| Spindle, double | 0.448 to 2.321 | 0.755 to 1.903 |
| Loom, both charges | −0.381 to 1.301 | −0.105 to 1.007 |

The other two incoming comparisons admit zero on both laws.
So does every change of receiver wait with the incoming
wait fixed. Subtract the unit change from the charged
change at the same receiving wait. On pooled Spindle the
bounds are −1.897 to 1.596 for an immediate receiver and
−1.768 to 2.252 for a receiver that waited. The same
absence of a resolved excess holds separately for each
charge. Keep all components when subtracting circular sets.

### How to cover the unknown angles

The [calculation](paired_phase.py) uses the [five terms
of the amplitude](hold.py). Call the probability of the
recorded sign \(p_l(\theta)\) and its frozen forecast
\(v_l\), clipped to \([10^{-12},1-10^{-12}]\).
The joint log ratio is \(\sum_l\log(v_l/p_l)\). Reject
above \(\log 8000\), giving risk at most 0.001 across the
eight groups by the union bound.

For each box, take \(u_l\) to be the larger of the centre
probability and \(10^{-5}\). By convexity a lower bound is

\[
 \sum_l\{\log(v_l/u_l)+1-p_l(\theta)/u_l\}.
\]

Expand the probabilities by pairing amplitude terms.
For the resulting real Fourier sum with coefficients \(a_f\),
subtract from its centre value
\(r\|\nabla\|_1+r^2\sum_f |a_f|\|f\|_1^2/2\),
where \(r\) is the box half-width. This bounds the
linear term and Taylor remainder everywhere in the box.
Discard a box only when the lower bound exceeds the
cutoff by more than \(10^{-6}\). Subdivide to depth ten.
From depth seven, a centre whose tangent passes can keep
its entire doublet interval. This shortcut can widen the
set. An empty group retains the circle. An independent
check compares the bound to direct sign probabilities.
The calculation uses floating point.

## Can a drifting detector explain both answers?

Let \(D_{ij}\) denote charged minus unit doublet phase when
the charged hand waits \(i\) reports and the unit hand waits
\(j\). Allow a different common doublet phase \(t_e\)
at **every** exchange \(e\). At fixed triplet angle \(x\)
write the plus probabilities as

\[
 p_c=A_c+\Re(B_c e^{-i(D_{ij}+t_e)}),\qquad
 p_u=A_u+\Re(B_u e^{-it_e}).
\]

Here \(A=|L|^2+|c|^2\), \(B=2\bar L c\), where \(L\) is the
triplet amplitude and \(c\) the doublet coefficient.
For any two real weights the contribution beyond the base
is bounded above by

\[
 |w_c B_c e^{-iD_{ij}}+w_u B_u|.
\]

This bound applies even if the offset follows the settings.
The [fixed-triplet reader](drift.py) divides the difference
circle into 256 bins of radius \(r=\pi/256\). Add
\(2\sin(r/2)\min(|w_c B_c|,|w_u B_u|)\) to the centre bound.
Either term can take the rotation inside the modulus.

At each exchange try twenty equally spaced lines through the
origin. Take the direction along each line that favours the
frozen prediction over the base. Choose the largest predicted
gap above the padded bound and weight the direction by its
positive part. These choices use no answer from the test.
Sum the observed weighted signs (plus counts as one) less
their base and padded bound, and divide by the Euclidean
norm of all weights. Hoeffding's inequality excludes a bin
above \(\sqrt{\log(4000)/2}\) with padding \(10^{-6}\).
A zero norm gives no exclusion. Only a bin containing the
true difference needs to pass, so the four age pairs together
cost risk at most 0.001.

### Remove the triplet calibration

The [free-rate reader](unknown_turn.py) also lets the two
hands share any triplet angle per report, separate for each
pair of waits. It uses the two fitted angles only to choose
tests. Take eight equally spaced trial triplet angles and
the learned one. Pair each with eight trial differences.
For each of these 72 settings construct the weights above
at zero bin radius and normalize the whole vector. For an
exchange with nonzero weight and complex sum \(z\) inside
the modulus, use

\[
 |z|\le (|z|^2/h+h)/2.
\]

Fix \(h\) at the larger of the trial modulus and
\(0.03(|w_c|+|w_u|)\). Zero weights contribute zero.
The upper bound holds at **all** angles for this one choice
of weights and \(h\). Use cutoff \(\sqrt{\log(4000\cdot72)/2}\)
to allow any of these tests to exclude an angle.

The score after this subtraction is a constant plus a first
harmonic in \(D\). Both coefficients have degree at most two
in \(x\). Each triplet amplitude uses powers zero through two
of \(e^{-ix}\). Pairing an amplitude with a conjugate takes
differences of those powers. Five equally spaced evaluations
in \(x\) thus recover each coefficient exactly in exact
arithmetic. Use the same gradient and curvature padding as
above on \(256^2\) closed squares, with \(10^{-6}\) numerical
slack. Keep each difference with any surviving triplet rate.

| Law and triplet setting, both charges | Neither waits, \(D_{00}\) | Unit alone waits, \(D_{01}\) | Both wait, \(D_{11}\) |
|---|---:|---:|---:|
| Spindle, fitted | −0.221 to 0.172 | −1.743 to −1.055 | −0.639 to 0.884 |
| Spindle, supplied π/6 | −0.221 to 0.172 | −1.768 to −1.079 | −0.639 to 0.884 |
| Spindle, free | −0.442 to 0.442 | −2.013 to −0.589 | −1.277 to 1.350 |
| Loom, supplied zero | −0.123 to 0.172 | −0.860 to −0.049 | −0.786 to 0.860 |
| Loom, free | −0.418 to 0.442 | −1.449 to 0.442 | −1.498 to 1.375 |

On Spindle with free triplet rate the difference
\(D_{01}-D_{00}\) lies between −2.455 and −0.147 radians
modulo a turn. In the two separate charge groups \(D_{01}\)
also excludes zero, though the sets for \(D_{01}\) and
\(D_{00}\) overlap. The reverse case \(D_{10}\) leaves the
whole circle on Spindle. Only 408 exchanges have this order
of waits. Loom permits zero in each group with free rate.
The deposits retain the disconnected sets.

### Does the charge add a turn?

Use \(D_{11}-D_{00}\). The two hands at each appointment
have equal reset counts. A fixed phase difference between
roles cancels. On pooled Spindle with free triplet rate the
bounds are −1.719 to 1.792 radians. With the supplied
triplet calibration they are −0.810 to 1.105. Both include
zero. A [synthetic control](test_counterflow.py) changes the
charged analyser by two radians on repeated settings with
random shared drift. A test aimed at that change separates
it from zero. The control checks sensitivity on those
settings with generated answers.

## 2b · What remains tied?

An arbitrary common shift drops out of a comparison at
one appointment. A shift specific to one role can survive.
Multiplying the charged doublet coefficient by
\(e^{-i\epsilon i}\) has exactly the effect of an extra
turn \(\epsilon\) on a charged wait \(i\). No sign here
can distinguish these explanations. That requires an
independent calibration or a different measurement before
the transfer.

These are readings at a contact. No light signal has a
separate emission and later reception in this comparison.
A link from phase to proper duration, an identified species
and a rest energy remain open. No cosmological time or
expansion law enters.

## Replay

Use the [146 earlier settlements](README.md#which-readings-are-shared)
and [two standalone sets of 48](BLIND.md#reproduce) for the
preparations, archive addresses, kernels and SHA-256 digests.
Each command checks the manifests and both deliveries.
Compare parsed numbers allowing for floating point rounding.

~~~sh
p=model.candidate_laws.unison_spindle.registration
python -B -m "$p.paired_phase" temp/validation temp/receivers temp/native
python -B -m "$p.drift" temp/validation temp/receivers temp/native
python -B -m "$p.unknown_turn" temp/validation temp/receivers temp/native
python -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison_spindle/registration/test_counterflow.py
~~~
