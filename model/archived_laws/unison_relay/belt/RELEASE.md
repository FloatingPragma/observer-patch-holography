# Releasing the charged preparation

**The first directional prediction failed.** A double inside the
cut and a vacancy outside already fix the sign of the total
transfer. Turning the preparation around reversed the first
free movement in all 192 comparisons. A detector intervention
then located how the two motions can come apart.

[Original panel](read.json) · [Reversal plan](MIRROR_PLAN.md) ·
[Reversal archive](mirror.npz) · [Reader](release.py) ·
[Comparisons](release.json) · [Detector interventions](HAND.md)

## 1 · A forced sign

On the [64 fresh matched triples](PLAN.md), count each origin's
writes in its own reference periods of $\pi/(6\ln3)$. At write
36 there is a double at 12 for positive pulses or at 16 for
negative pulses. There is a vacancy at 19. The other 18 homes are
single. On 37 all holds end. No subsequent transfer or detector
outcome is supplied. Each run ends with 20 singles. The cuts
and visits come from the complete received histories.

Write $X$ for the sum of loads minus one per home inside the cut.
At 36 it is one. Each following gain vector $f$ changes $X$ by
$w^\top f$. A split of two adjacent loads can move or annihilate
the double and vacancy, never create a new pair. Thus
$X\in\{-1,0,1\}$, with final value zero. The cumulative gain
starting from release is always in $\{-2,-1,0\}$ and ends at −1
for **both** source signs and the blank. A flow opposing either
polarity cannot be established with that statistic.

Loop kicks have zero projection on $w$. In the calibrated
electric cost, the contribution along the cut direction is

$$
 K_\parallel = \frac{(6q+X-1)^2}{72},\qquad
 K_\parallel(\text{end})-K_\parallel(36)=\frac1{72}-\frac q6 .
$$

Use the final raw close projected onto $w/6$ as an independent
check. Subtract its error variance $3/6$ before dividing its
square by two. Settlement is decided by the load repair before
that close noise can enter the next order. The estimator can
be negative. The prediction concerns one projection of one
field term. The full energy balance is open.

## 2a · What does the next movement see?

With no active sign on 36, contact priority is
$d\,p-|d|/2$ for the previous load difference $d$ and previous
measured close $p$. At a double on 12 only its contact with
13 has a nonzero change to this score from the six-edge addition.
At 16 no such contact exists. In seven of the 128 signed versus
blank comparisons a first free gain changed, all with a double
on 12. The total number of active writes changed in 47 comparisons.

An additional calculation after seeing the first totals forecasts
the conditional mean. Take the order determined by 36. On 37 each
odd split is fair, each even split exact, so the two conditional
means become their average. Iterate these linear averages through
that order. This predicts an expectation without seeing any of
the free offers. All visits and actual outcomes were checked
separately on the settlements. Seventeen priorities with the
source present changed the predicted net mean across the 128
comparisons.

| $q$ | First net gain, total over 64 | Predicted total | Reversed loads at the same field sign | Final projected cost, predicted | Mean from final closes |
|---|---:|---:|---:|---:|---:|
| −1 | −28 | −26.53 | +31 | 0.68056 | 0.67363 |
| 0 | −30 | −27.33 | +30 | 0.01389 | −0.01208 |
| +1 | −31 | −28.58 | +28 | 0.34722 | 0.25814 |

These small differences give little discrimination of the
priority models. For example, the squared error in predicting
individual first gains at negative $q$ is 20.90 with the
measured priority and 20.80 with the sign-reversed priority.

## 2b · Which records account for a change of trajectory?

For each arm, [reverse](mirror_runs.py) the opening loads and
offer and close errors, preserve the loop errors and share the
detector uniforms. This changes both the sign of the field and
the types of the moving defects. The table groups reversed
arms by their new sign. The experiment used 8,283 writes and
3,840 matching [delivery seals](mirror_receipts.json).

All first free gains reverse on every seam. In 34 of 192 pairs
some movement fails to reverse later, first on write 38 or
after. Each failure follows differing detector signs and a
change of visits. The total durations differ in 24 pairs. The
[56 follow-up executions](HAND.md) show that changing a single
previous detector draw can repair the first disagreement in
each of the 34 selected pairs. Changing all differing draws at
that write restores opposite movement through consent in 29,
then five pairs diverge again. A causal effect of the detector
on movement is established on these preparations. A persistent
body obeying a common gravitational response remains open.
