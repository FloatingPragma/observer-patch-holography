# What does one sample per write determine?

**2a · Homes 0 and 319 can reject a common response for the seven
third-band instruments on some individual histories.** Two distinct
responses match the layout prediction. The pooled result repeats
on eight unconditioned runs. It needs the calculated magnetic drive.

## Inputs and withheld readings

Use the [Spindle transfer](../field_transfer.py) and the
[detector model](../../unison_loom/RELATIVITY.md). The corner
incidence and areas determine the ordered modes and their coupling
values $k$. The first two multiplets have three and five directions.
The third has seven. A projection uses all the delivered homes.

The initial lower minus upper electric contrast fixes the initial
link rotations. The signed transactions fix the current. To obtain
the magnetic correction $m$, propagate the complete nonlinear
connection from those inputs using the original operations. This
retains the network as part of the predictor. No simulator link
history, generator seed, loop report, opening average, closing or
hand sign enters the source. Direct early propagation and this
calculation agree within $1.3\times10^{-12}$ on the two panels.
The long propagation uses the same arithmetic as the generator.
Small changes of precision can matter on long histories.

The detector reads opening momentum $P$, loop $G=kX+m$ and closing
momentum $P'$. With $h=s=1/3$,

$$
P'=P+J-hkG,\qquad X'=X+hP'.
$$

Condition on the public contrasts and load words. The independent
classical errors have variances $(1,\alpha,1)/s$. The
[quantum detector](../../unison_loom/QUANTUM_SURFACE.md) adds
initial fluctuations and probe kicks at supplied action 0.000109.
The [scores](sampling.json) use the complete covariance. The
classical model is viable. In the low bands the pooled log score
difference on the neutral histories is 0.017 nats.

## A faster clock between readings

Write $\theta=2\arcsin(hk/2)$. For any integer $n\ge0$ put
$\varphi=\theta+2\pi n$, $\omega=\varphi/h$ and
$A=\sqrt{\varphi/\sin\varphi}$. Take $X=Aq$ and
$P=\pi_q/A+hk^2X/2$. A kick $A(J-hkm)$ on $\pi_q$ followed by
a harmonic rotation through $\varphi$ gives the two recurrences
above. The transformation preserves the commutator. The quiet
variance depends on $A^2/\omega=h/\sin\theta$ and is independent
of $n$ in the reported coordinates. The same recurrence propagates
the pointer kicks. This argument allows changes in oscillator
normalization and impulse coupling. An independently calibrated
coupling or a sub-write measurement could distinguish the branches.
The [two-frequency hand](../RADAR.md) does not measure the
continuous field phase between these samples.

The [comparison](sampling.py) uses
$\varphi_\ell^2=M^2+v^2 L_\ell$. On a round wall
$L_\ell=\ell(\ell+1)$. In a flat ball take the first regular
Neumann radial mode, so $L_\ell$ is the square of the first
positive root of $j'_\ell$. The two observed layout values fix
$M^2,v^2$ for each choice of winding. On the principal branch
the Neumann mass squared is negative, −0.00682. Exclude that
choice. The slow surface speed is 0.1202393.

**2b · Orders and flight budgets.** For the eight neutral and
twelve archival layouts, test every appointment at its arc length,
waiting for both previous slots. With free station epochs the
largest required speed is 1.302775. With common epochs it is
2.587426. The first admissible common windings with free epochs are
5 on the surface and 8 on the ball. The [schedules](sampling.json)
allow extra positive delays at every slot. With synchronized labels
use 18 and 30 respectively. The first pair checks flight feasibility
only. A comparison of simultaneous fields with displaced station
epochs would need a sampling map. The [Robin example](INTERIOR.md)
allows common epochs and unequal windings between bands.

## Predict the next band

For the third degree the predicted gain is
$2\sin((\varphi_3-2\pi n)/2)/h$. Keep the prior drive and detector.
For a contrast towards the discrete prediction, whiten the residual
from the proposed means, then project it onto the unit vector from
those means towards the layout forecast in those same coordinates.

| Neutral pool | Speed per write | Third gain | Squared error on 36,225 reports | Contrast z |
|---|---:|---:|---:|---:|
| Slow surface | 0.12024 | 1.24377 | 37,226 | 37.85 |
| Surface with 5 turns | 1.39721 | 1.42686 | 61,493 | 160.31 |
| Neumann ball with 8 turns | 1.34998 | 1.37295 | 51,446 | 125.14 |

The two-band quantum score is 41,536.6 for 41,400 readings
(upper tail 0.317). The third-band upper tails and contrast
probabilities all fall below 0.01/8. The [design](PLAN.md)
accounts for a fourth branch even though it fails positivity.
These predictions use prior knowledge of a third-band mismatch
on other histories.

## Can any one frequency work?

The following test eliminates the initial oscillator, including
its unknown displacement. Let $p_t$ be the average of a closing
and its following opening. Take the single available sample at
each endpoint. For write $t$ use

$$
p_t-p_{t-1}-J_t+hk G_t,\qquad
G_{t+1}-G_t-(m_{t+1}-m_t)-hk p_t .
$$

The second expression ends one write earlier.
[Lean](Wall.lean) checks the drift cancellation. For the first
expression the measured $G_t$ suffices even with unknown $m$.
In each group choose a single contrast before using its outcomes.
If the stacked residuals are $(D+kK)y-f$, weight them with
$w=V_*^{-1}K\hat y_*$ using the conditional layout forecast and
its residual covariance. Sum across group members. This choice
uses the split calibration for power even under the common null.
Its null mean vanishes at the true coupling regardless of the
choice of fixed weights.

For any candidate $k$ the variance follows from the pointer errors
through $D+kK$. Add independent kick variances
$9\kappa^2sk^2/\alpha$ and $18\kappa^2sk^2$ respectively. Two
momentum probes kick $X$ between successive loops. The
[covariance test](test_dipole.py) also propagates every initial
and probe disturbance directly. Use the largest variance for
$0\le\kappa\le0.000109$. The projected residual is linear in $k$
and its variance quadratic. Invert the two-sided Gaussian test
by solving the quadratic inequality. Intersect the resulting
sets for a common gain. This covers any constant rotation that
retains the stated detector and recurrence, including different
windings or a radial potential that preserves the multiplet.

| [Preparation](README.md) and equations | Three directions | Four directions |
|---|---:|---:|
| Layout forecast | 1.19075 | 1.26228 |
| [Neutral](split.json), both | 1.1779 to 1.1988 | 1.2517 to 1.2710 |
| [Check](validation.json), both | 1.1713 to 1.2338 | 1.2514 to 1.3025 |
| Check, momentum alone | 0.8504 to 1.2927 | 1.0308 to 1.5223 |

Intervals round outwards. The [neutral analysis](split.py)
follows inspection of the third-band misses. It allows 1% family
error over two groups and nine comparisons. The intervals separate
on L2-721171, L2-721179 and L2-721226 individually. The
[check](validation.py) includes both low bands and both methods
over nine comparisons at 1% family error. It separates only
after pooling. Its single histories last 20 to 605 writes.
The two low gains 0.51750 and 0.88498 lie within their pooled
intervals [0.5046, 0.5316] and [0.8695, 0.8940].

This exclusion leaves multiple radial modes, different couplings
or a response respecting the icosahedral splitting available.
The split is visible on the surface itself. It supplies no evidence
for a radial dimension or a gravitational source.
