# Which launch reached home 0?

**One extra bit matters.** Two triples of recorded settings
give the same three-dimensional survey coordinate. They predict
different signals at other homes. The distant loop reports favour
the actual choice on all eight settled Spindle spheres.
Keeping one bit with the coordinate restores the predictions for
that triple, given the other settings and transfer records.

**One receiver can see a difference.** In a separate test of three
choices together, home 0 picks the recorded combination on seven
histories. The starting odds already pick six. On L2-6093 the
combination gets more likely after the measurements and still loses
to a rival. The comparison uses that home's own detector answers.
Other homes supply settings when their journals arrive.

[Settlements and clock](README.md) · [Choice of signals](launch.py)
· [Distant predictions](launch_signal.py) · [Results](launch_signal.json)
· [One receiver](launch_origin.py) · [Local results](launch_origin.json)
· [Clock and radius tests](LAUNCH_CLOCK.md) · [Lean](Fringes.lean)
· [Independent checks](test_launch.py)

## 1 · What is kept fixed?

Take the [eight recorded settlements](manifest.json) and verify both
deliveries, at 0 and 79 on L1 or 0 and 319 on L2. Count a copied
report once. Keep the contact order, load words, active stopping
point and subsequent contrast settings. Use active writes 1 through
24 or the earlier stop. A label belongs to the home that wrote it.
These comparisons are retrospective. The predictions condition on
the settings and transfers in that interval. The answers are absent
from the predictors. No simulator checkpoint, seed, sign outcome or
receipt hash supplies a field value.

A **launch** is the first three contacts along the
[opening hexagon survey](../unison_loom/AXES.md). Its oriented
angles are the measured opening differences divided by $\sqrt{12}$,
with a minus sign on reverse traversals. The three turns on
axes $a,b,c$ give the unit quaternion

$$
x=U_c(\gamma)U_b(\beta)U_a(\alpha).
$$

The remaining three give a question $n$. The phase-corrected
doublet report has real mean $2n\cdot x$, imaginary mean zero
and independent variance 3 per component. This statement concerns
the corrected answer. Keeping the raw phase or the three settings
would give the observer more information.

**Two solutions.** Let $u=R_x a$ for the spatial rotation of
the quaternion, and take $\delta$ from the
[axis calculation](../unison_loom/AXES.md#L78). Then

$$
c\cdot u=1/5+(4/5)\cos(\beta-\delta).
$$

Away from the two endpoints there are two choices of $\beta$
modulo $2\pi$. For each, rotation around $c$ to match $u$
determines $\gamma$ modulo $2\pi$. The remaining rotation around
$a$ determines $\alpha$ with the correct spinor sign. Adding
$2\pi$ on an even number of axes preserves that sign.
The physical five-level port turns have period $2\pi$ because
their eigenvalues in the generator are $0,1,-1$.

For odd total load, keep the comparison winner by choosing a
representative with the required sign. Even totals impose no
sign restriction. Adding $4\pi$ multiples always permits this.
Thus both choices support the same transaction history and
trigger times. No change of repair, intervention on a settled
history or second observed outcome is being claimed.

**One bit suffices on this domain.** Given the port order,
orientations, signed $x$ and the side of the cosine, all three
port matrices are fixed. The [recurrence](../unison_loom/law.py)
then fixes the law of later loop readings, electric closings and
hand signs conditional on the other settings and transfers.
The opening contrast magnitudes themselves cannot be recovered.
This result applies to replacing one known triple. The proposed
bit need only be retained by the reader. The journal already
contains it.

## 2a · How do the detectors distinguish the two solutions?

Each of three outside loops shares exactly one of the three
launch edges. Hold the other settings fixed. The two complex
trace means of outside loop $j$ are

$$
A_{3j}+B_{3j} e^{i s_j z_j},\qquad
A_{2j}+B_{2j} e^{-i s_j z_j}.
$$

Here $z_j$ is the native contact angle and $s_j$ gives the
outside orientation. Each formula follows by expanding the
port turn into its two rank-one projectors and the identity.
If either coefficient is nonzero, the two quadratures identify
that phase in the conditional mean. On the eight selected launches
all 24 doublet magnitudes lie between 0.320 and 0.991.
Consequently the two solutions have different observable laws.
A single noisy reading can still favour the wrong choice.

**A unit conversion cannot match the two rulers.** The independent
outside reports have diagonal Fisher metric in the three angles,
with entries $(|B_{3j}|^2+|B_{2j}|^2)/3$. These are constant
as the triple varies. For the [angular survey](LABELLED_RULER.md)
use its ideal maximum over questions, proportional to $|dx|^2$.
In traversal angles the first two derivatives have squared
norm $1/4$ and inner product $a\cdot b/4=-1/(4\sqrt5)$.
This follows by removing the common unitary rotations from the
two tangent vectors. Equal and opposite simultaneous steps
therefore have different lengths. A diagonal metric gives them
the same length. The [calculation](launch_metric.py) checks
the [outside means](launch_metric.json) and the tests differentiate
the quaternion map. The [Lean identity](Fringes.lean) uses the
nonzero cross term. This rules out a common scalar calibration
of these two statistical metrics, including the central survey
where the contact correction has zero first derivative.
Different instruments can have different information in one
physical space. Neither metric alone identifies a spacetime.

## What would guessing without a signal achieve?

The continuous model gives independent standard normal native
angles. On conditioning on $x$ one must include the inverse
Jacobian and all allowed wraps. The absolute volume derivative of
the quaternion map is $|(a\times b)\cdot R_b(-\beta)c|/8$.
It equals $(4/5)|\sin(\beta-\delta)|/8$, the same on both
solutions. Their weights are therefore proportional to sums of
$\exp(-\sum_j z_j^2/2)$ over allowed turns. Only the odd winners
restrict the signs. Subsequent transfers depend on fresh comparisons
and the same incoming loads. The ideal contrast noise cancels
the shared electric mean.

The reader reduces each angle to a principal value and sums
wraps from −3 to 3, with the required parity. A legal representative
has two absolute angles at most $2\pi$ and one at most $4\pi$.
A missing term has at least one angle of magnitude $7\pi$ or
more. Summing the Gaussian tails makes the relative truncation
error less than $10^{-50}$ in exact arithmetic. The independent
tests sum a larger box and compare weights within $10^{-11}$.
These are continuous-instrument calculations evaluated at the
recorded precision. They do not establish secrecy against a
reader of additional digits or the actual settings.

Pack disjoint first triples greedily by corner address, 15 per
L1 and 75 per L2. Ranking uses their signed coordinates, odd
winners and layout. It never uses their hidden branch. For each
pair of alternatives put

$$
S=p(1-p)\sum_j4\sin^2((z_{0j}-z_{1j})/2),
$$

where $p$ is the first solution's conditional weight. Other
unmasked settings stay fixed. Conditioning on the choice of
triple leaves these weights unchanged. The tests use previously
studied histories. The numbers below are conditional diagnostics
on these archives.

## One launch and many distant detectors

Take the largest $S$ per sphere. Count distance in corner edges
from the four corners incident to the three turns. Only their
loops can change at the opening. Each update uses the two loops
at a link, so possible dependence spreads at most one corner edge
per update. All early differences are zero. Suppressing the loop
force removes the distant field response. These are controls on
the predicted means. Neither check measures first arrival.

Use loop answers at distance at least two. For electric closings
require both corners remote. For signs require all three corners
of the receiving home remote. In the paired comparison keep a
loop only when a remote home witnessing it also reports a sign
that write. Use the smallest such address once. The table gives
natural log likelihood gains for the recorded branch against
the other. Positive entries favour the recorded setting.

| History | Launch corner | Prior on actual | Loops | Closings | Paired loops | Signs |
|---|---:|---:|---:|---:|---:|---:|
| L1-6092 | 20 | .964 | 138.38 | 42.88 | 30.16 | 1.25 |
| L1-7092 | 19 | .524 | .92 | .55 | .60 | <.01 |
| L1-8092 | 23 | .543 | 33.95 | 11.43 | 13.08 | 2.56 |
| L1-9092 | 30 | .848 | 4.67 | .25 | 3.66 | −.28 |
| L2-6093 | 130 | .476 | 163.63 | 92.23 | 20.58 | 2.13 |
| L2-7093 | 70 | .784 | 236.07 | 84.17 | 71.35 | 18.22 |
| L2-8093 | 43 | .652 | 221.33 | 85.43 | 69.39 | 7.35 |
| L2-9093 | 19 | .493 | 233.70 | 90.82 | 61.52 | 8.12 |

There are 63,444 loop components. The squared residual divided
by 3 sums to 63,676.88 for the actual branch. The 45,000
closing components give 45,637.85. The panels share a launch.
A large likelihood gain against one wrong waveform does not
imply thousands of independent choices. If the answers carry
no information about the branches given the public settings,
enumerate all 256 assignments at their conditional weights.
The upper tail of the summed loop gain is **0.02788**.
The separate hand comparison on 5,139 signs gives 0.03741.
These tests overlap.

Keeping the mean of the two predicted waveforms fixed, shift
their signed half-difference one write earlier or later on
the interior labels. The observed gains against those shifts
are 166.16 and 138.55. This times a component of the response
on write labels. The [hand test](LAUNCH_CLOCK.md) checks the
interaction independently with binary answers.

## 2b · A receiver at the centre of its own view

Restrict answers to [the receiver's three loops and three
contacts](../../archived_laws/unison/observer.py). For each receiver separately
select three disjoint triples with minimum distance $d\ge2$
from its three corners, ranked by $S/d^2$. Erase all nine
launch settings and predict the eight words of three bits.
Here each bit replaces the first triple only. No overlapping
question from another survey is given to the reader.
The settings are compared after delivery. Only local loop
reports and closings count as evidence of influence.

| Receiver across histories | Local components | Right by prior | Right by likelihood alone | Right using both | Evidence factor |
|---|---:|---:|---:|---:|---:|
| Home 0 | 2,295 | 6 of 8 | 5 of 8 | 7 of 8 | 107.53 |
| Home 79 or 319 | 2,295 | 6 of 8 | 4 of 8 | 8 of 8 | 328.32 |

For example, home 0 on L2-6093 compares launches 130, 49 and
96. The recorded word 001 rises from probability .146 to .303.
The joint prediction still favours 101. The other receiver uses
a different trio. Never multiply the two receiver results.

Let $L_b$ denote the likelihood assigned to the local answers
under word $b$ with prior $w_b$. Use the factor
$L_b/\sum_j w_j L_j$ evaluated at the actual word.
For fixed answers the average over $w$ is one.
If the answers are independent of the words under the stated
conditioning, the probability of a factor at least $k$ is
at most $1/k$. Apply this to the product across independent
bookings at the fixed endpoint. [Lean](Fringes.lean) checks
the finite average and tail bound. The intermediate traces are
descriptive. No early stopping rule is assumed.

**Implication for an expanding description.** Put this receiver
at its own comoving origin. In the [flat expanding
chart](INBOXES.md), take light speed one, common clock period
$P$, $h=HP>0$ and physical source distance $rP$ at emission.
A signal arriving in $t$ periods requires

$$
r\le (1-e^{-ht})/h,\qquad rh<1 .
$$

This follows by integrating the null speed in comoving
coordinates. [Lean](Fringes.lean) checks the strict inequality.
A reading that puts every selected fresh launch beyond the
receiver's event horizon predicts no local dependence, assuming
local transmission, independent preparations and no side channel
through the compared settings. Under those assumptions the primary
factor gives a tail bound of 0.00930 against joint independence.
This is a pooled comparison. It identifies neither an individual
horizon crossing nor a radius for each launch. Common causes,
nonlocal coding, conditioning on additional answers or identifying
a different physical source would change the test.

Flat space and a sufficiently slow expansion both permit reception.
Recovering expansion still needs calibrated ranges and relative
clock readings for these same events, as in the [spacetime
paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2010).
