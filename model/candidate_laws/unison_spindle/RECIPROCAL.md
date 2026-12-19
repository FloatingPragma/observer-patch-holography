# Does the field observers read also carry the repair impulse?

**2a · The measurement.** Yes, the measured electric change follows
the recorded current after accounting for the measured loop force.
On eight settled Spindle spheres the response is **1.152** in
units where the native law predicts one. Forcing a thermal pair
to be as quiet as the reports by subtracting its two components
also weakens its response if that very difference couples to
the source. The tested primitive charge then gives incompatible
requirements. A single driven oscillator per mode can meet both
tests with a sufficiently small action. The records leave that
calibration open.

[Reader](reciprocal.py) · [Measurements and bounds](reciprocal.json) ·
[Independent checks](test_reciprocal.py) · [Thermal preparation](THERMAL.md) ·
[Paired alternative](PARTNER.md) · [Download records](https://floatingpragma.ai/experiments/lss202-data.html#data-spindle)

## What can two receivers verify?

**1 · Repair and 2b · shared comparisons.** Use the unchanged
Spindle law on L1-6092 through L1-9092 and L2-6093 through L2-9093
in steps of 1,000. For each settled sphere the two receivers
0 and 79 or 0 and 319 match the [delivered packets](manifest.json).
Use all 420 active origin writes, counted once. The experiment
compares the three reports from the same active write on each
local clock. It needs no global time, length unit or placement
of a home in space.

For each real angular mode let $O,G,C$ be the opening, loop and
closing measurements in the [calibrated basis](THERMAL.md).
Project the signed load changes onto the same edge column to
obtain the current $J$. Form

$$
D=C-O+hkG,\qquad
s^2=3(2+\alpha h^2 k^2),\qquad
w=J/s^2.
$$

The measured loop term cancels the force in the momentum step.
The opening cancels the unknown pre-existing momentum. This
works even for an arbitrary nonlinear drive shared by the probe
and the step. Conditional on the settings, the native detectors
give independent errors of total variance $s^2$ in $D$.
The difference of the two opening reports which chooses the
transfer is independent of their average under the specified
equal-variance Gaussian calibration.

Set $I=\sum wJ$ and $\widehat b=\sum wD/I$. The comparison uses
every active write, including those outside the stable numerical
forecast. The second implementation computes the same statistic
directly in seam and corner coordinates.

| Histories | Active writes | Information I | Measured gain | Conservative lower bound | Faithful pair at ordinary clock |
|---|---:|---:|---:|---:|---:|
| L1 | 58 | 9.077 | 1.170 | 0.237 | 0.223 |
| L2 | 362 | 22.978 | 1.145 | 0.572 | 0.069 |
| Pooled | 420 | 32.055 | 1.152 | 0.663 | 0.112 |

The native prediction differs from the pooled measurement by
0.86 native standard deviations. The level rows are diagnostics.
The combined test below uses the pooled statistic once.

## What does reciprocity mean here?

Use the source phase $\exp(iqJX)$ from the
[determinant character](THERMAL.md) on the measured angular
coordinate. Denote the public commutator by $[X,P]=6i\epsilon$.
Conjugating $P$ by that source gives a momentum change
$6q\epsilon J$. Thus the gain is $b=6q\epsilon$. The action in
the underlying convention is $\kappa=1/(6q)$.
A direct oscillator with $\epsilon=\kappa$ gives unit gain.

For the [faithful paired read](PARTNER.md) one gets instead
$b=\tanh^2(\theta/(2u))$. At the ordinary hand clock this gives
the last column above. The two fast clocks give pooled gains
below $1.3\times10^{-15}$. Driving one constituent independently
produces unit gain, but then the source couples to a different
combination from the one in the probes. The test keeps the same
linear observable, a fixed scalar source charge, the angular
step and the calibrated meters. It does not cover every possible
coupling of matter to a field.

## How much can the instrument disturb the comparison?

Ignore the signs for this statistic. An opening kick to $X$
appears in both the loop and the force and cancels. A closing
kick occurs after the reading. The independent loop pointer adds
momentum variance $3\epsilon^2 k^2/\alpha$. This gives at most
$\sum w^2 k^2/(12\alpha)=0.811$ in the pooled numerator when
$0\le b\le1$ and $q\ge1$.

The [exchangers](feedback.py) apply a central phase with block
values $1/3,-1/2$. Tracing a hand after its last exchange in
a write gives an equal mixture of the two momentum kicks.
All hands with an exchange are read and reset in that write.
The pulse and transport matrices preserve the two blocks and
the current settings ignore the signs. Thus the block choices
are independent when marginalizing over signs. The common
mean cancels by opposite traversals. Each centred kick has
magnitude $5/12$ times the signed path and $6\epsilon$.

Let $T_{tij}$ be the signed path coefficient at write $t$ for
hand $i$ and mode $j$. Allow independent constant gains in
$[0,1]$ for each level and band $B$. The hand contribution to
the numerator has sub-Gaussian variance proxy bounded by

$$
(5/12)^2\sum_{t,i}\left(\sum_B
\left|\sum_{j\in B} T_{tij}w_{tj}\right|\right)^2
\le 0.393.
$$

This follows from $\cosh x\le e^{x^2/2}$ for each centred block
choice. The pointer and meter contributions are Gaussian.
The same calculation can be made on the linear combination
of the commuting pointer outputs. The imprecision and conjugate
kick of each Gaussian pointer have zero symmetrized covariance.

The pooled width is at most 0.179911 after adding these two
costs to $I$ and dividing the square root by $I$.
For the current-weighted mean gain $\bar b$ the upper tail at gap
$d>0$ is at most $\exp(-d^2/(2\,\mathrm{width}^2))$.
At 0.025 this requires $\bar b\ge0.66343$. For the ordinary
faithful pair the observed upper tail is at most $5.6\times10^{-8}$.
This calculation places no bound on the thermal opening noise
because that noise cancels.

## An independent requirement from the scatter

Use the [phase-space density bound](THERMAL.md) separately for
each level and band on the early reports. Keep a displacement
covariant joint read of the two quiet coordinates with unit
displacement gain. In this linear model a change in the opening
adds $U$ times that change to the readings. The linear estimate
maps it back by $LU=I$. After averaging over signs the extra hand
kicks are independent random displacements, so covariance survives.
A fixed offset in the predicted mean simply moves the observed ball.

For $m$ modes with squared radius $R^2$ the probability of that
ball is at most $(1.5qR^2/b)^m/m!$ at positive gain. Inverting at
tail 0.005 gives these upper bounds, rounded up.

| Quantity | L1 dipole | L1 quadrupole | L2 dipole | L2 quadrupole |
|---|---:|---:|---:|---:|
| $b/q$ | 0.479 | 0.287 | 0.461 | 0.114 |

Combine the four unrounded bounds using the same $I$ weights
as the current measurement, capping each gain at one.
For $q=1$ this gives **at most 0.275**, for $q=2$ **at most 0.550**.
Both contradict the required **at least 0.663**. The inequalities
overlap at $q=3$. Overlap alone gives no successful model.
The four ball tests and one pooled lower bound cost at most
$4(0.005)+0.025=0.045$ for this fixed family by the union bound.
The measurements overlap, so their probabilities should never
be multiplied. The records were used in earlier studies and
this is an exploratory constraint. The result is conditional on
the meter, covariance and source hypotheses.

## A simpler construction that survives

Use **one** angular oscillator per mode. Give it the same quiet
modular increment as the hand, the calibrated nonlinearity and
the same source coordinate the instruments see. Drop the mirror.
For a sufficiency example, take one integer power for both
meshes and both bands at a given clock reading,

$$
q=256\lceil u\rceil^2,\qquad
\epsilon=1/(6q),\qquad
v=\epsilon\coth(\theta/(2u)).
$$

The constant is a convenient upper estimate. For $u\ge0.47$
and every measured $\theta>0.17$,
$\coth(\theta/(2u))\le1+2u/\theta<16u$.
Thus $q\ge\coth^2(\theta/(2u))$. Both action and quiet variance
are no larger than for the faithful paired read. The gain $6q\epsilon$
is exactly one. The same Gaussian pointer and hand interaction
bounds apply. This choice uses no measured residuals and makes
no optimality claim.

| Hand clock | Supplied power | Log gain on 3,672 analogue reports before hand feedback | Bound on change of any decision probability after feedback |
|---|---:|---:|---:|
| Ordinary | 256 | −0.577 | 1, uninformative |
| F30 | $5.797\times10^{15}$ | $-2.06\times10^{-7}$ | 0.01451 |
| F60 | $2.007\times10^{28}$ | $-1.42\times10^{-13}$ | 0.00000688 |

The bounds refer to the [specified joint menu](PARTNER.md) under
the actual settings, including the 6,307 carried-hand exchanges.
The power changes between hypotheses. Faster and faster hidden
turns can be accompanied by smaller and smaller actions. This
makes the finite observations close to the native prediction
without selecting a physical charge or measuring quantum noise.
A classical conditional calculation still fits.

**2b · What remains for an observer's world.** The fast clocks
also admit a [static travel assignment](WINDING.md) with extreme
redshift. The table does not measure that redshift. The assumed
centre of that chart differs from the homes. A discriminating
comparison needs an independent action or clock calibration and
a timed return from an independently ranged source. No expansion
about each observer, gravity sourced by the measured currents,
or particle identification follows from these readings.

The [joint clock comparison](ACTION_CLOCK.md) allows a different
gain on each band. At fixed field tolerance the power can grow
linearly with the clock rate. A [three-pulse test](PULSE_CLOCK.md)
would probe the public action without selecting a source power.

[Reproduce the analysis](README.md#replay)
