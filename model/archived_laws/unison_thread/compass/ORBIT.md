# Can an arbitrary electrical phase hide a stopped clock?

**The triplet turn is detectable on both panels under the
registered randomization.** A change in the scalar doublet phase
is still indistinguishable from an electrical phase of suitable
size. This result concerns one particular part of the clock.

[Plan and preparation](PLAN.md) · [Measurements](README.md) ·
[Weights](orbit.py) · [Calculation](score.py) · [Finite proof](Orbit.lean)
· [Independent controls](test_orbit_check.py)

## 2a · Preserve the unknown phase

Use all 554 actual releases in the [two panels](README.md).
The first three components of the hand have a distinguished axis.
The free turn leaves that axis fixed and advances both other
directions by $\pi/6$. The electrical phase of the central current
acts equally on all three. Any scalar change on the other two
levels is also equivalent to a relative phase between the blocks.
[One binary detector](../clock_source/README.md) cannot separate
those scalar changes.

For each release give the rival a different arbitrary relative
phase, including a random mixture. To obtain a comparison it must
hold across certain randomized pulse settings. After the first
write use contacts of the live discrepancy with a single through
the release write up to cancellation. Require that no other tracked
hand traverses such a contact. To verify that condition count all
opening discrepancies including unreleased paths and neutral tails.

On the supplied ideal Gaussian instrument the marked pulse
magnitudes $|\mathrm{lo}-\mathrm{hi}|/\sqrt{12}$ are independent
standard half normals. Their signs are already fixed. These
magnitudes do not change contact choices, subsequent field
updates or appointments on this preparation. The first write
also initializes the links and is deliberately excluded. Condition
on all other settings and the cyclic order of each list of
magnitudes up to rotation. The disjoint lists have independent
uniform rotation indices. Use the rotation starting at the
smallest magnitude as the canonical list. Recompute only the
conditional predictions at the other positions. The experiment
contributes the **one actual sign** at its measured position.
A list of length one supplies no randomization.

The joint distribution of all additional phases must be independent
of the **whole vector** of realized rotation indices given this
background. Phases may be mutually correlated. Given those phases,
settings and paths, the sign model uses independent draws. Dependence
on other paths' realized indices could defeat a product bound even
if each phase were independent of its own index alone.

## Why the normalization works

At position $j$ the rival probability is $a_j+b_j\cdot u$,
$\|u\|\le1$, within numerical allowance $\epsilon=10^{-7}$.
The vector $u$ represents a phase or mixture shared across
the list. Use positive raw weights $w_{j,-},w_{j,+}$ and write
$d_j=w_{j,+}-w_{j,-}$. Overbars denote the uniform average over
the entire list. The mean weight is bounded above by

$$
 \overline{w_-+da}+\|\overline{db}\|
       +\epsilon\,\overline{|d|}.
$$

This follows by maximizing a linear form on the disk. Divide the
weights by this expression plus another $\epsilon$ for arithmetic.
[Lean](Orbit.lean) checks the bound and the finite mixture step.
It assumes the stated errors and conditional structure. Floating
point probabilities, pseudorandom draws and physical independence
lie outside the proof.

For power, approximate the closest rival mixture to the nominal
probabilities in average cross entropy. Use the ratios of the
nominal probabilities to that mixture with padding and positive
floors. This fit sees every possible position with equal weight
before looking up the realized position or outcome. Accuracy of
the optimizer is immaterial to the bound. The normalized weights
multiply to a nonnegative statistic of mean at most one under the
rival. Markov's inequality gives a threshold of $\log600=6.397$
for six tests at combined error at most 0.01. The ordinary
sensitivity calculation in the forecast file uses mean log
weights under the nominal probabilities.

## Readings

| Rival triplet advance | L3 log product | L2 log product | L3 without like meetings | L2 without like meetings |
|---|---:|---:|---:|---:|
| Stop throughout | 17.174 | 16.244 | 7.238 | 3.634 |
| Stop only on writes with live moves | 14.498 | 11.874 | 5.759 | 4.532 |
| Divide by $1+10Q_t$ | 9.174 | 1.492 | 3.488 | −0.150 |

The last two columns are descriptive controls on 117 and 76
releases. The full results rely on Thread's path convention at
like meetings. The 6,943 and 4,823 possible positions are
calculated settings, never extra observations. The controls
rebuild paths, rotate the realized assignments, propagate full
matrices and check the mean bound. Allowing the phase to vary
with the realized position breaks the bound in a control.

The [local cost](../clock_source/README.md) is $Q_t=\sum c_e^2/24$
over incident seams at the incoming home, with $c_e$ the predicted
central electric component before that write. The coefficient ten
defines a large slowdown for comparison. Its value was chosen
from the scale of earlier costs. The [opening meters](calibration.json)
bound their sum from below by 149.15 on L3 and 109.64 on L2
in the stated calibration. With arbitrary static offsets removed,
the bounds for the varying parts are 63.75 and 36.88.
These sums count repeated visits. They have a different spatial
support from the [three angular modes](LATE.md).

Only L3 excludes that particular slowdown with the nuisance phases.
There is no universal clock calibration, evidence of a redshift,
or independent resolution of the second clock frequency here.
