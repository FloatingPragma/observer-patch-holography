# Can the observer use one step for both instruments?

**2a · Measurements.** Compare a hand phase to the change in the
electric readings per unit of accumulated loop force. On the 320-home
spheres the two permit the proposed relative calibration. Halving
or doubling it fails this comparison. The result uses the raw
readings. The eight smooth coefficients alone give a much weaker test.

**1 · 2b.** Use the [same settled records](manifest.json) delivered
to 0 and 79 or 319. The intervals below use consecutive active writes
of the paired origins, stopping at 24 or earlier settlement. No
appointment counter is taken as proper time.

[Plan](STEP_PLAN.md) · [Reader](step.py) · [Intervals](step.json)
· [Independent checks](test_field_time.py) · [Drift calibration](DRIFT_TEST.md)
· [Clock requirements](RELATIVISTIC_CLOCK.md)

## A comparison without dynamical replay

For each seam use its recorded gain J, closing electric report c
and the independent average o of the two opening readings. Project
the imaginary loop traces onto z as in [electric balance](BALANCE.md).
Put \(B=C\operatorname{diag}(6/\deg)\) using the orientation there.
L accumulates writes from the first through t. Keep only t with a
next active write. Form
\[
 W=c_t-LJ,\qquad Y=o_{t+1}-LJ,\qquad X=-LzB^T .
\]
The proposed electric step b predicts that Y and bX have equal means.
W measures that same signal independently. The reader can weight its
comparison by W without looking at Y or z. For low modes replace W
by its projection onto the [eight transverse patterns](SURFACE.md).
Use \(w=(I+LL^T/4)^{-1}W\) to downweight long accumulations.
This retrospective weight uses multiple closings. No data from
an unrecorded link trajectory enter.

Under the independent Gaussian instrument, condition on the
comparison differences, transactions and W. The statistic
\[
 Z(b)=\frac{\langle w,Y-bX\rangle}
 {\sqrt{(\|w\|^2+(13/25)b^2\|L^TwB\|^2)/s}}
\]
is standard normal at the proposed b. Sum the numerators and squared
denominators over histories before taking the ratio. The displayed
intervals invert the normal comparison. A near-zero weight along the
true signal can leave the slope unbounded.

For a phase reading use [the actual hand signs](CLOCK_FIT.md).
Keep every first-write sign and every later sign of a hand that has
stayed home during that write. A crossing forces a reset at its end.
Thus any preceding silent writes of that hand are local. The opening
turns determine the first links, so this subset needs **no link
evolution**. A test disables both the drift and the loop calculation
and reproduces these probabilities. Use L1 to freeze a phase
reference for L2. The confidence set uses likelihood ratios against
that fixed reference as in the hand test.

## What the readings allow

| Active comparisons | All seam b | Low-mode b | Hand radians per write |
|---|---|---|---|
| L1 through 24 | 0.199–0.412 | −0.196–0.334 | 0.115–1.041 on 202 signs |
| L2 through 24 | 0.260–0.360 | −0.039–5.806 | 0.360–0.732 on 736 signs |
| L2 through 24 without 6093 | 0.256–0.375 | Unbounded | 0.310–0.748 on 549 signs |
| L1 entire active histories | 0.199–0.414 | −0.208–0.317 | — |
| L2 entire active histories | 0.302–0.374 | 0.178–1.666 | — |

Use error 0.05/3 per interval. Within the primary L2 window the
three sets have at least 95% joint coverage under their hypotheses,
by a union bound. This allowance does not cover every row at once.
There is a tension on L1. Over complete histories the low-mode
comparison gives \(Z(1/3)=-2.53\). The first window barely retains
1/3. These observations limit the strength of any common-step claim.

The settings are b = 1/3 and phase = π/6, so the proposed ratio
is π/2. On the no-winding branch the ratio divided by π/2 lies
in **[0.636, 1.795]** from the L2 raw and sign intervals, and
**[0.526, 1.862]** without 6093. The reference ratio is supplied.
The measured quantities are a force gain and a phase. A change of
force units, clock frequency or winding convention changes the
interpretation.

The [write-two drift test](DRIFT_TEST.md) checks the second use
of h in the link turn. With the first kick and trace response
calibrated, it retains 1/3. The weaker independent measurements
have very little power. These tests provide consistency checks for
the [conditional field](RELATIVITY.md). An observer still needs
independent moving standards and signal exchanges to infer a common
proper geometry. See the [pairwise clock cycles and scorecard](RELATIVISTIC_CLOCK.md).
