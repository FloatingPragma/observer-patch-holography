# Which phases can carry the recorded transfers?

**2a and 2b.** The [two measured angular responses](../dipole_clock/BANDS.md)
require at least two and three whole turns for a **massless**
field in the proposed regular ball. This conclusion needs no
minimum speed. With a common mass, the recorded hand exchanges
give the same minimum on 71 of 136 Spindle histories. There is a
weaker minimum on every history. All statements assume the
angular calibration below. No exchange measures an absolute
velocity or establishes the ball.

[Plan](TRANSIT_PLAN.md) · [Cycle witnesses](transit.json) ·
[Reader](transit.py) · [Electric cost](FLOOR.md)

## Bound the two radial responses

Assume a flat unit ball and one constant free speed $v>0$ in
wall radii per active write. Keep the **first** radial eigenvalue
$\lambda_\ell$ for each angular degree, a common Robin parameter
$\beta\ge0$ or the Dirichlet limit, and the positive canonical
orientation in [the energy calculation](WORK.md). In radians
per write let

$$
\varphi_i=\theta_i+2\pi n_i,\qquad
\varphi_i^2=M^2+v^2\lambda_i,\qquad M^2\ge0.
$$

The calibrated mesh phases are $\theta_1=0.17271320\ldots$ and
$\theta_2=0.29607399\ldots$. Matching this sampled free map
exactly is a premise. The measurements test it at finite precision.

The radial Rayleigh quotient has denominator $\int_0^1r^2f^2 dr$
and numerator
$\int_0^1(r^2f'^2+\ell(\ell+1)f^2)dr+\beta f(1)^2$.
Thus $\lambda_2-\lambda_1\ge4$, $\lambda_1\ge2$ and
$\lambda_1\le21$ by the trial function $r(1-r)$.
Two sharper inequalities are useful,

$$
\lambda_2/\lambda_1<2.6,\qquad \lambda_2-\lambda_1>6.78.
$$

To see this, write $\lambda=q^2$ and differentiate
$qj_\ell'(q)+\beta j_\ell(q)=0$ using the
[spherical Bessel equation](https://dlmf.nist.gov/10.47#E1).
This gives
$\lambda'=2\lambda/(\lambda+\beta^2-\beta-\ell(\ell+1))$.
The denominator is positive. It is twice $\lambda$ times
$\int_0^1r^2j_\ell(qr)^2 dr/j_\ell(q)^2$ by integration
of the radial equation differentiated in $\lambda$.
The gap of at least four implies the logarithmic derivative
of $\lambda_2$ is no larger than that of $\lambda_1$.
Their ratio therefore starts at its largest value.

At $\beta=0$ the first two derivative zeros lie in
$(2.08,2.09)$ and $(3.34,3.35)$ respectively.
[Derivative recurrence](https://dlmf.nist.gov/10.51#E2) ·
[Interval sign checks](test_work.py)
Both functions are positive through their brackets. For $j_1$
use $\sin q-q\cos q$ whose derivative is $q\sin q$ and whose
value at 3.35 is positive. For $j_2$ use $(q^3 j_2)'=q^3j_1$.
The derivative of $q^2j_\ell'$ changes sign just once on
this interval by the differential equation. These bounds give
the ratio below 2.6 and initial gap above 6.78. The gap increases
because the sign of its derivative is the sign of

$$
(\lambda_2-\lambda_1)(\beta^2-\beta)+6\lambda_1-2\lambda_2>0.
$$

Use $\beta^2-\beta\ge-1/4$ and the ratio bound.
The limiting inequalities follow by continuity to Dirichlet.
[Lean](Work.lean) checks the sign and speed algebra. The
differential identities and numerical brackets are separate.

## The possible cheaper branches

Since $\varphi_2>\varphi_1$ and
$\varphi_2^2/\varphi_1^2\le2.6$, $n_1=0$ is impossible.
At $n_1=1$ the only option is $n_2=1$. At $n_1=2$ the
only option cheaper in either component than $(2,3)$ is $(2,2)$.
Larger $n_1$ implies $n_2\ge3$.

* For $M=0$ either equal-turn ratio squared is below 1.04,
  while the spectral ratio exceeds $1+4/21$. Hence both fail.
  The [existing calibration](../dipole_clock/INTERIOR.md)
  realizes $(2,3)$.
* Allowing mass, the squared phase differences for the two
  cheaper pairs are below 1.609 and 3.159 respectively.
  Divide by the radial gap. The speeds are below 0.488 and
  0.683. Even the elementary gap of four gives 0.635 and
  0.889. These bounds also prove the winding claim for the
  original test with $v\ge2$.

## What two receivers can verify on a single sphere

Adopt the [registered hand trips](../wall_clock/README.md)
in a leading flat geometry with the delivered station bearings.
Require each contact to wait until both preceding appointments
are complete. Each moving hand needs at least the straight
chord, allowing a journey away from the surface. Assign zero
duration to all other contacts. In a second test charge every
contact the chord, which adds a signal premise. One clock
period is one active write at each station. Each home can
choose a separate constant epoch.

For a dependency path in one write from home $i$ to $j$, its
summed charged lengths obey $L\le v+o_j-o_i$, with offsets
expressed in length units. Average around a cycle of such
inequalities. The offsets cancel even when the paths come
from different writes. This is a cycle of **bounds**. Every
actual dependency still runs forward in its own history.
[Path calculation](../causal_clock/placement.py) ·
[Independent verification](transit.py)

The optimizer suggests a cycle. A separate pass uses earliest
legal layers, checks both endpoint words and bounds every
chord from below in units of $10^{-7}$ with interval arithmetic
on the chart. It reconstructs a path for each term and checks
integer lengths. The table counts lower witnesses above 0.683.

| Settled L2 sample | Hand exchanges | All contacts | Largest hand lower bound, rounded down |
|---|---:|---:|---:|
| Original ball | 15/28 | 28/28 | 0.80588 |
| Clock | 7/12 | 12/12 | 0.80588 |
| PR validation | 25/48 | 48/48 | 0.95476 |
| PR receivers | 24/48 | 48/48 | 1.01594 |

Every hand lower bound exceeds 0.567. Thus $(2,2)$ is a
componentwise lower bound even allowing a separate speed
per sphere. Each panel has at least one witness forcing
$(2,3)$ for a speed common to that panel. With a signal at
every appointment all 136 lower bounds exceed 0.894.

**Example for homes 0 and 319 after delivery.** On L2-507093
the path from 95 to 245 in write 31 requires at least
1.0121704, the reverse path in write 4 at least 0.7144247.
Thus $v\ge0.86329755$. At closing 6, the conditional electric
cost is 208.52 against 121.61 and 118.01 in the two work
conventions, 126.31 for the full discrete field and 116.41
for its corrected cost. This is a calculation on the delivered
controls. The two single-cut meter scores are only 1.39 and 1.57.
They do not resolve the gap on that sphere.

A different station calibration, faster paths through a different
metric, a varying clock rate, higher radial responses or a hand
exchange with no corresponding trip changes the inference.
A causal order alone does not measure any of these distances.
