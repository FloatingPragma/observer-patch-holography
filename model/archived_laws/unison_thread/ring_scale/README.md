# Can 397 tell how a moving charge returned?

**Yes, for two specified paths in a prepared comparison.** On the
1,280-home sphere, observer 397 can distinguish the paths using its
later loop readings in a single delivered history with the revealing
words covered. This requires calibrated predictions for both paths
and the other transfers. A fresh test on a 320-home sphere leaves
the path unresolved by local meters. A proposed physical placement
fails a timing check even allowing an expanding comoving ball.

[Route measurements and fresh test](ROUTE.md)
· [Gravity, expansion and an exact ambiguity](GRAVITY.md)
· [Inputs and replay](REPLAY.md)

## 1 · Which history supplies the scale?

Use the [ordinary L3 opening 1643001](../one_write/LARGE.md) of
[Unison Thread](../README.md). It reaches consent after 850 active
writes. At its own seal 894, 397 has the full common record. At 893,
394 has the same active reports. The trip from 397 via 440 to 397
occurs between closes 53 and 55 on 397's clock. One active write
advances the reference clock by $\pi/(6\log 3)$. There is no
measured duration for an individual contact. The two identified
steps cover the trip. Their physical interpretation is tested
[separately](GRAVITY.md).

The [plan](PLAN.md) specified five more complete executions on
this opening. Reverse only the designated fresh offer pairs.
The priority rule, hand, field update, detector errors and stop
rule retain their original roles. Every arm runs until consent.
Each also gets a second legal service replay. The [manifest](manifest.json)
and [eleven deliveries](view/hashes.json) include the ordinary history
and five earlier controls. All eleven prefixes through 52 agree.
A [separate preparation](../one_write/FORK.md) changes one remote
closing error on 54 in three of the earlier controls.

| Additional preparation | Changed offer pairs | Active writes |
|---|---|---:|
| prior | 394–397 on 53 | 889 |
| stay | all three at 397 on 54 | 912 |
| one | 394–441 on 54 | 1,777 |
| wait | 441–443 on 55 | 917 |
| near | 443–440 on 55 | 1,308 |

These are coupled interventions. No individual observer sees both
arms in its journal. Each reported reading comes from delivery.
The random stream is checked during packaging only. The reader
gets no simulator state or seed.

## 2a · Recovering both coefficients during the trip

Use the [action convention](../../unison_loom/ACTION.md) with unit
calibration to be checked. Let $J_e$ be the signed change in load
at the smaller endpoint on one encounter. Both endpoint words
determine it. Let $B_{ev}$ be the sign of edge $e$ in the detector
orientation of corner $v$, zero off that ring. For the two complex
traces at a corner let $I=(2\Im y_3-3\Im y_2)/5$, and put
$O_{ev}=-6B_{ev}/\deg v$. Let $C$ denote the electrical closing
report. In a matched pair of trials with common detector errors
the central part of the proposed step gives

$$
 \Delta(C_t-C_{t-1})=\gamma_t\Delta J_t+b_t O\Delta I_t .
$$

First change the transfer with a common past. The two preceding
closes and the present loop reports agree between the paired arms.
This fixes $\gamma_t$ on the incident edges of 394. Use original
versus stay at 54 and original versus wait at 55. Then perturb the
previous write to give the force a nonzero contrast. Use original
versus prior at 54 and original versus launch at 55. Fit $b_t$
by projection on the three incident edges of 394, using just its
three corner reports and the local current and close changes.
Test the remaining 1,917 edges and the opening means on the next
write. The omitted and one-step delayed forces both predict zero
for the residual response at 394 on these preparations.

The drift $d_t$ has a different test. The gain acts by the
block-scalar generator $Y=i\operatorname{diag}(1/3,1/3,1/3,-1/2,-1/2)$.
It commutes with each factor in the two blocks. For common incoming
links and earlier gains, a change in winding $w=\sum_e B_{ev}J_e$
therefore changes the next complex report by a phase on its
signal. With unknown shared additive error $e$ and complex amplitude
$a$, each report is $y_w=e+az^w$. Infer the two values of $z$
**separately**, using
$(y_{1}-y_0)/(y_0-y_{-1})$. The proposed phases are
$d_t\gamma_t/3$ and $-d_t\gamma_t/2$. The three winding inputs
require the other homes' words. The actual traces are available
at 394.

| Write | Corner | Preparations at −1, 0, 1 | Measured angles in radians | Largest local miss without force |
|---|---:|---|---|---:|
| 54 | 153 | launch, stay, one | +0.111111, −0.166667 | 0.11885 |
| 55 | 335 | short, wait, near | +0.111111, −0.166667 | 0.12579 |

At both steps $\gamma=1$, $b=1/3$ and $d\gamma=1/3$ modulo
$12\pi$ to numerical precision. The measured rotations obey
$|z_3^3z_2^2-1|<6\times10^{-14}$. Withhold the original winding
2 at 54 and the four specified readings at 55, including winding
5. The largest complex prediction error is below $2.2\times10^{-14}$.
The largest electrical error on other edges is below $2\times10^{-15}$.
These settings were withheld from the three-point calculation.
Some contrasts had already been studied. With independent errors
even the largest adjacent complex increment is below 0.101 in
units of the per-coordinate contrast standard deviation. Matched
errors explain the precision here.

[Reader](read.py) · [All settings and residuals](reading.json)
· [Linear reciprocal alternatives](../route_reciprocity/README.md)

## Extra turns

The phase ratios alone leave extra turns. With unit gain take
$d=1/3+12\pi k$, $k\ge0$ at each step. The
[absolute test](ALIAS_PLAN.md) supplies the first pulse, ordinary
steps through 53 and calibrated kicks through 55. It uses the
[original delivery](prior.json), including both parties' transfer
words reduced to gains. Test 81 combinations of $k=0,\ldots,8$
independently at 54 and 55. For each predict the absolute loop
reports at 55 and 56 and opening averages at 56. Predict a fourth
outcome separately, the opening average on 57 less the signed
transfer at 56. This last correction requires a later word.

| Outcomes | Coordinates | Ordinary residual sum in variance units | Upper tail | Smallest log advantage | Choices within a factor 100 |
|---|---:|---:|---:|---:|---:|
| 397 only, first three | 27 | 32.88 | 0.201 | 0.979 | 8 |
| 397 only, all four | 30 | 39.78 | 0.109 | 2.260 | 6 |
| Outside 394 and 397, first three | 7,019 | 7,028.37 | 0.466 | 690.59 | 1 |
| Outside 394 and 397, all four | 8,934 | 8,993.01 | 0.328 | 726.56 | 1 |

The clocks and apparatus designate the tested family. Conditioning
on the gain record preserves the loop and mean error law because
only the preceding **closing** meter and fresh offer **difference**
affect subsequent priorities and splits. The first pulse uses the
first difference. Each held real coordinate has variance three.
The score uses only one history, with the two incident sets
excluded in the larger comparison. The log scores are conditional
likelihoods of the masked outcomes. They omit other information
that the recorded itinerary itself may carry. The most competitive
outside alternative is $(0,3)$. Independent numerical forecasts
change any log ratio by less than 0.00035 on this grid. The
full-packet inference is retrospective. It cannot exclude all
windings, other preparations or different couplings.

A separate restriction covers all positive extra turns if the
same step must be linearly stable under repetition near the quiet
source-free configuration. A central perturbation has
$e'=e-b\lambda a,\ a'=a+d e'$ on an eigenmode of
$B\operatorname{diag}(6/\deg v)B^\top$. The determinant is one
and trace $2-bd\lambda$, hence stability requires $bd\lambda\le4$.
The first mode above the constant, triplet and quintet has
$\lambda=0.3716400$ with numerical residual below $5\times10^{-14}$.
Even the first extra turn has $bd>12.67$, giving a growing multiplier
above 2.27 on this mode. For an exact coarser check the positive
semidefinite matrix has trace $6$ times the number of corners and
rank at most that number. Some mode therefore has $\lambda\ge6$.
This is a conditional stability argument. The recorded noisy
trajectory was never replaced by weak-field evolution.

[Forecasts](lifts.py) · [All scores](lifts.json)
· [Mode check](bound.json) · [What this constrains in 3+1 dimensions](GRAVITY.md)
