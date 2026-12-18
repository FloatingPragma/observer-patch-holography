# Can the two replies have one linear response?

**2a · The two slopes differ even at zero gradient.**
On the 96-home velocity line, the negative and the vacancy
give responses within 1% of each other under the alternating
preparation. Their intervals are disjoint. They also change
between the first and second halves of the flight. The
discrepancy survives replacing a finite push by the derivative
at zero. It survives the change of paired clock too.

[Plan](LIMIT_PLAN.md) · [Preparations](experiment.py)
· [Inverse](limit.py) · [Independent differentiation](test_motion.py)
· [Clock, launches and uncertainty](README.md)

## Two questions instead of a small difference

Use the [two standing inputs](../../dimer/FINITE.md#can-one-read-the-predicted-beat)
prepared with alternating contrast one. Lower and upper name
the two preparations, indexed by increasing phase on the
[repeated line](../../dimer/PROOF.md#lines-at-the-supplied-fields).
They need not be stationary on the finite guide. These
extended inputs differ from the launch used to test arrival.
The negative reading is at seat $x$, the vacancy at seat $y$.
Let $X=(x+y)/2$. Apply a phase $e^{iqX}$ to the input $u$.
This operation is supplied. It factors into a local phase on
the negative and another on the empty seat.

Let $A$ denote a terminal yes effect pulled back through
the release. Put $\mu=\langle u,Xu\rangle$,
$\sigma=\|(X-\mu)u\|$ and $v=(X-\mu)u/\sigma$.
The two inputs $(u\pm i v)/\sqrt2$ have unit norm.
Write $p_\pm$ for their answers. Then

$$
 \left.\frac{d}{dq}
 \langle e^{iqX}u,A e^{iqX}u\rangle\right|_{q=0}
 =i\langle u,[A,X]u\rangle
 =\sigma(p_+-p_-).
$$

The component parallel to $u$ cancels. No linearity
assumption over a nonzero interval is needed. The input
apparatus supplies the centered vectors. On separate
unshifted copies measure the first two moments of
$X/(n-1)$ by accepting the reported midpoint with that
probability or its square. These probabilities calibrate
the standard deviation used by the reader. Retain the
uncertainty of both. The measured spreads exceed 3.84 seats
on Level 202 and 17.93 on Level 4.

For each of those two additional preparations per line read
both positions on both clocks with the same phase scans.
Fit their velocities by the same linear combinations as in
the [localized test](README.md#what-moved). The formula above
commutes with those combinations. Compare the result
$\chi$ with the central difference
$[v_{\rm seat}(q)-v_{\rm seat}(-q)]/(2q)$ on independently
shifted copies. The check propagates $u$ and $iXu$
directly, differentiates the position probabilities and
then independently fits the observed window.

## Readings

All entries are changes of velocity in seats per list per
radian of gradient per seat. Each cell gives the negative
reading followed by the vacancy reading. Radii including
rounding are below .001 for Level 202 and .006 for Level 4
in this table. The clocks share the midpoint calibration.
Each uses its own measurements of the two preparations.

| Line and input | At zero | At ±.05 | At ±.1 |
|---|---:|---:|---:|
| Level 202 lower | −.5155, −.5030 | −.5034, −.4890 | −.4688, −.4490 |
| Level 202 upper | .2206, .3426 | .2107, .3301 | .1826, .2946 |
| Level 4 lower | −9.7598, −9.7100 | −4.1927, −4.1947 | −.3654, −.4053 |
| Level 4 upper | 10.0145, 9.9715 | 4.0805, 4.0719 | .0416, .0469 |

At ±.05 the Level 4 lower responses are indistinguishable
at the measured precision. At zero they separate. On the
upper input at zero the responses over lists 30 to 45 are
10.814 and 10.711. Over 45 to 60 they are 8.739 and 8.735.
Each half-window radius is below .012. The change with
window exceeds the disagreement between the two positions.

Under the deposited fields with the same upper input on
Level 4 the zero responses are .0013 and −.2961 with
radii below .006. With electric price removed they are
−.0299 and −.0101 to the same precision. The sign of
the deposited charge response alone is unresolved.

## What this tests about inertia

A particularly simple interpretation would replace the
prepared input by a single narrow branch of the repeated
line with angle $\theta(K)$ per list. Since $K$ measures
phase per two seats, translating both readings by two
adds $2q$ to the preparation phase. If the shifted input
follows just that branch, its velocity in seats per list
is $2\theta'(K+2q)$ and its differential is $4\theta''(K)$.
At $K=\pi$ the predicted upper values would be 84.840
and 69.480 respectively, within .004 from the
[enclosures](../../dimer/PROOF.md#lines-at-the-supplied-fields).
They fail by a wide margin. The finite packet, the ends
and a change of the mixture of branches can affect this
comparison. It leaves the unlimited-line result intact.

**2b · Scope.** The controls exclude treating either finite
slope as a common constant of these two readers across the
tested intervals. A composite excitation can have internal
motion. The difference does not exclude it. Relating the
gradient to a calibrated impulse, a list to proper time and
a branch to a species requires further measurements. The
reciprocal of a slope here cannot supply an electron mass.
