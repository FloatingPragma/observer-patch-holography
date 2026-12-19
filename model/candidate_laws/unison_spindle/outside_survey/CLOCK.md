# Does the statistical radius change a clock?

**2a and 2b · Reweighting these records leaves a conditional
clock reading fixed.** This is a test of one proposed link from
the statistical survey to geometry. It uses the measurement
settings held fixed in the clock comparison. Other settings
occur with different frequencies after the reweighting.

## A clock on the same comparison

Use [L2-826093](../conditional_entropy/sample/spindle/records/L2-826093),
the original unpulsed Spindle history. Homes 0 and 319 verify
the same active reports. At active labels 20 and 21 take edge
140 joining 258 and 270, and the next matched edge 270 in the
same block. The first is a return with a reset on both sides
at label 20. Each hand crosses once on label 21. The two
meetings are one active turn apart, calibrated to
$\pi/(6\log3)$ modular units under the reference flow.

Both counts are three. The observed contrast signs, ordered as
in [the outside test](MEASURE.md#hide-the-route), are
$(+,-,+,+)$ and $(+,+,+,+)$. The matched fraction is $5/8$.
The one-sided detector happens to agree. At label 21 the hand
answers delivered from 270 and 258 were both minus. The archive
was selected to test sensitivity and supplies no independent
estimate of a plus probability from these two signs.

Write $f$ for the multiplicative gain of the first transfer's
phase contribution, and $u$ for the duration of the single free
turn in active labels. These are the [two earlier clock
questions](../reunion_clock/README.md). The first column below
gives the predicted probability of a plus sign at $f=u=1$.
The others give its derivatives.

| Final home | Plus probability | Gain | Duration |
|---|---:|---:|---:|
| 270 | 0.230013 | −0.079920 | −0.247096 |
| 258 | 0.321848 | 0.057221 | −0.283475 |

[Interval calculation](clock.py) · [Readings and enclosures](clock.json)

The determinant of the last two columns is between 0.03679453
and 0.03679455. To check it, rebuild all the link products and
matrix exponentials from the delivered opening settings and
transaction gains through write 20. Apply the measured port
turns before and after the sole return crossing to the two
reset detectors. Differentiate the complex amplitudes before
taking twice the real part of their product with the conjugate
amplitude. This uses 384-bit interval arithmetic with the
received binary values as inputs to the mathematical instrument.
The [direct implementation](../reunion_clock/test_compare.py)
checks the native floating forecasts separately. Interval
enclosures describe the conditional model. They give no
uncertainty interval on physical time.

## A restriction on using this ruler

Let $D$ contain the measured openings, earlier closings,
transactions and trigger masks used for selection, the link
forecast and the clock experiment. Let $B$ be the two hand
answers, withheld. In the Spindle law the measured inputs,
transfers and trigger masks do not depend on the hand answers.
A reset has the same preparation after either sign. Both
[statistical rulers](AREA.md) change the weights by a function
of $D$ and, if used, an independent question choice. For any
positive weight $w(D)$ on these settings,

$$
 \Pr_w(B\mid D)=
 \frac{\mathbb E[w(D)\mathbf 1_B\mid D]}
      {\mathbb E[w(D)\mid D]}=\Pr(B\mid D).
$$

For the continuous controls use the conditional probability
kernel of the law on the retained support. The marked settings
lie away from comparator ties. The interval result and continuity
give the same local rank on a neighbourhood. Holding the other
settings fixed, the inverse function theorem now makes $(f,u)$
locally unique from the two probabilities. Moving the survey
weight continuously away from its reference cannot change this
common duration, even with a compensating change of this one
phase gain. The requirement is agreement of the conditional
laws on the common support. Two observed minus signs alone
could not enforce it.

For example, reading every survey angle as the position of
the same resting clock at a fixed centre interval and assigning
it $u=\cos\chi$ would change the duration at every nonzero
small angle. That fails here if the same two hands, controls
and reference are supposed to measure it. This comparison uses
the [vacuum example](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1815)
only to specify an alternative. The returning hands actually
move, and no evidence requires a resting-clock interpretation.

This leaves open changes in the distribution of clock settings,
a trajectory with independently measured motion, a distinct
lapse reference or a real intervention on the repair. In
particular it does not rule out gravity or a time-dependent
spatial geometry. A useful independent test would predict a
return delay or focusing from the source before conditioning
on the route that carries that effect.
