# Can transfer and noise set the clock together?

**On the measured angular bands, a faster thermal clock
requires a smaller action.** Even allowing four different
responses to the current, the [reciprocal](RECIPROCAL.md)
oscillator with the specified probes requires $u/q<0.01703$
in the joint test below. Here $u$ is the modular increment
of one write and $q$ is the supplied integer power of the
source character. The eight histories leave $q$ free.
At fixed tolerance it suffices to increase $q$ linearly with
$u$ to hide fast turns in the angular reports and feedback.
A [pulse experiment](PULSE_CLOCK.md) could test the missing
action calibration.

[Reader](action_clock.py) · [Checks](test_action_clock.py)
· [Algebra](PulseClock.lean)

## 2a · Which data enter?

Use the eight [Spindle records](manifest.json), LF SHA-256
`ef85f323a14f79bf09aba688bdedbb84afb9e25c174f05976971be1a47210767`.
On each 80-home history observers 0 and 79 agree on the
delivered packets. On the 320-home histories they are 0 and
319. Pool histories externally. Use one copy per origin. Fix
the contrasts, transfers, aperture, pulse settings and resets.
Sign values do not select settings. Keep the two calibrated
[angular bands](THERMAL.md) and their principal positive
frequencies. A different lift of the angular step changes
the noise test.

Use all 420 active writes for the [impulse](reciprocal.py).
Use up to 24 writes per history for the [noise](thermal.py)
to limit numerical error in the drive, giving 3,672 real
reports. Both measurements use the same preparation.
The current comparison cancels the loop force. The noise
comparison keeps the native nonlinear calculation as a fixed
centre. No mean is fitted to the residuals.

## 2b · From four noisy responses to one limit

Allow one constant gain $b_j\in[0,1]$ per level and band.
Use the same observable for the measured field and the
source. Let $\epsilon_j$ be the public action, with
$[X_j,P_j]=6i\epsilon_j$. Require the public mode to have
a faithful thermal reference with the same $u$ as the hand.
By [reciprocity](RECIPROCAL.md) and the [thermal
variance](THERMAL.md),

$$
b_j=6q\epsilon_j,\qquad
v_j=\epsilon_j\coth(\theta_j/(2u))\ge
\frac{b_j u}{3q\theta_j}.
$$

Zero gain is allowed in the bounds by continuity. The measured
current response is 1.152. Its one-sided lower bound on
$\sum I_j b_j/\sum I_j$ is 0.6634347 at tail 0.025, with
information weights $I_j$ and the specified pointer and hand
disturbances. This step uses no measured hand frequency.

**Noise without an assumed minimum pointer variance.** In
each history and mode take the two-coordinate estimate
$\widehat z=Lr$ from the standardized residual $r$, with
$LU=1$ on the two opening coordinates. Keep the independent
Gaussian quiet inputs. After marginalizing over hand signs
the extra block kicks are independent displacements under
the [specified coupling](PARTNER.md). A fixed change in
mean or independent extra noise cannot increase the chance
of landing in a centred ball. Condition on the displacement
and integrate parallel sections along its direction.
Thus a necessary upper bound on $6\epsilon_j u=b_j u/q$
at lower tail 0.005 is

$$
h_j=3\theta_j\sum\|\widehat z\|^2/\chi^2_{d_j,0.005}.
$$

Here $d_j$ counts both coordinates for each mode and run.
For $z=u/q$ this requires $b_j\le\min(1,h_j/z)$.
The weighted sum can reach the lower gain bound only for
$z<0.06295$. Unit gain requires $z<0.02068$.
The union bound costs $0.025+4(0.005)=0.045$.

| Band | $d_j$ | $h_j$ | Squared length in meter units | Lower tail with meter alone |
|---|---:|---:|---:|---:|
| L1 dipole | 24 | 0.111405 | 19.672 | 0.28476 |
| L1 quadrupole | 40 | 0.099329 | 52.249 | 0.90712 |
| L2 dipole | 24 | 0.054677 | 25.361 | 0.61363 |
| L2 quadrupole | 40 | 0.020671 | 20.155 | 0.00375 |

**A discrepancy in the last band.** With the specified
independent meters the L2 quadrupole alone falls below the
0.005 cutoff even at zero action. Increasing the assumed
variance only worsens this one-sided comparison. The
calculation retains this result. A second implementation
uses the opposite contact convention and projects the original
residuals by orthogonal factorization. It gives the same
squared lengths within $10^{-6}$. The meters are drawn by
the [executable](../unison_loom/law.py). This exploratory
tail on selected records alone gives no basis for changing
their calibration.

**Joint comparison with the specified meters.** Test the
four bands together with a single lower tail, retaining all
128 coordinates. At meter variance alone their squared
length is 117.437 with lower tail 0.262. This is a different
statistic chosen after observing the band discrepancy.

Use the pointer covariance floor $B=(U^TU)^{-1}$ in each
history and mode. The opening thermal noise propagates with
unit gain into the estimate. The independent pointer
imprecision adds $B$ and the conjugate kicks add a positive
covariance. For fixed true $b,z$, whiten the estimate by
$B+b_j z\,I/(3\theta_j)$. Under the stated Gaussian model the
remaining covariance exceeds the identity in positive
semidefinite order. The extra contributions can be
represented as independent shifts. The same ball argument
therefore requires, at lower tail 0.025,

$$
T(b,z)=\sum\widehat z^T
\left[B+\frac{b_j z}{3\theta_j}I\right]^{-1}
\widehat z \ \ge \chi^2_{128,0.025}=98.575597\ldots .
$$

After diagonalizing $B$, every term is a nonnegative multiple
of the reciprocal of a positive affine function of one gain.
The sum decreases and is [convex](PulseClock.lean) in the
gains. Its maximum subject to the current constraint occurs
on the plane of minimum allowed mean, at a vertex. To see the
last step, vary any two interior gains in opposite weighted
directions until one hits an endpoint. By convexity one end
does at least as well. Repeat. Enumerating all ten vertices
covers the entire nuisance parameter set. The test only has
to cover the actual gains, so there is no multiple testing
cost for enumerating vertices. The current and noise tests
overlap. Their combined error budget is at most 0.05 for
this fixed comparison.

At the limiting $z=0.01702396\ldots$ the most permissive
vertex has gains $(0,0,0.80086,1)$ in table order. With unit
gain throughout the limit is $0.00537932$ rounded up.
The following lower limits on the integer power use the
unrounded roots and the supplied clock conversions.

| Proposed rate | Variable gain | Unit gain |
|---|---:|---:|
| $u=\pi/(6\log3)$ | 28 | 89 |
| At least one low turn | 336 | 1,064 |
| $\kappa=2\pi u\ge750$ | 7,012 | 22,190 |

These are necessary conditions. The [L2-only comparison](THERMAL.md)
is stronger for unit gain at some rates. No probability in this
analysis corrects for research choices across tests. The numerical
roots use floating point arithmetic. The independent calculation
checks the maximizing point and the response maps. These results
concern the specified linear measurement with independent quiet
inputs and the given transfer coupling. They leave a different
apparatus or a classical drive open.

## A matching growth law for the full recorded menu

For a fixed tolerance take one oscillator per mode with unit
gain, the same native drive and $q=\lceil K u\rceil$,
$K\ge1,\ u\ge0.47$. Use the same power across bands and
resolutions. For $\theta>0.17$,
$\coth(\theta/(2u))\le1+2u/\theta<16u$. Thus
$v<3/K$ and $\epsilon^2<1/(4K)$.
The [opening and kick maps](../unison_loom/quantum_surface.py)
give excess covariance

$$
0\le \Delta\le (3UU^T+VV^T/4)/K.
$$

Before the hands feed back, the [Gaussian comparison](PARTNER.md)
bounds total variation by the joint Frobenius norm of the
right side divided by $\sqrt8$. This costs at most $11362/K$
for all **10,080** real reports. The late means are shared by
construction. No late numerical extrapolation is needed.

Next retain the interaction with the hands. In the
[feedback bound](feedback.py) insert the same covariance
upper bound on the loop rows, undoing the whitening and the
mode gain. Sum the root mean square phase costs over writes
and all **6,307 exchanges**. This adds at most
$1044/\sqrt K$. An independent propagation of individual
pointer kicks and a second routing of the hands check
both constants. The total is an upper bound and can be
uninformative at small $K$.

Consequently a power growing linearly in the hand rate suffices
for any fixed positive field tolerance on this finite menu.
The measured restrictions above require at least linear growth
for a family that continues to meet those tests. Neither
coefficient is claimed optimal. Fixing $q$ once for all rates
removes this freedom.

**Do the [two shifted flights](SHIFTED_FLIGHT.md) survive?**
Use their common $u$ and $K=10^{34}$, hence one integer power
between $10^{106}$ and $10^{107}$ for both hypotheses.
The field and feedback allowance is below $1.05\times10^{-14}$.
The triplet axis turn and scalar doublet turn preserve both
block weights. The additional central interaction commutes
with these turns, so the feedback estimate holds on either
route. Adding the corresponding sign errors bounds the
difference between the two full joint distributions by
$2\times10^{-12}$, including all **11,763** signs.
This extremely small action is a supplied alternative.

There is also a direct comparison between routes at **any**
common action. Replace the free turns one at a time in the
joint hand and field circuit. Move the commuting high phases
to the end of each write along each fixed hand path. Low
errors and accumulated high errors have the same operator
norm bounds as in the sign calculation, even tensored with a
reference. Later measurements cannot increase trace distance.
The same route bound follows for shared block-preserving
interactions that commute with the scalar doublet phase along
each path. This last result compares the routes to each other.
At a given action the field measurements can challenge both.

## Reproduce

~~~sh
python -B -m model.candidate_laws.unison_spindle.action_clock
python -B -m pytest -q model/candidate_laws/unison_spindle/test_action_clock.py
~~~
