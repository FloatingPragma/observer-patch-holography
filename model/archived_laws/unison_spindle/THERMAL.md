# Can the hand and the angular field share a clock?

**2a · Observer measurements.** A quiet oscillator at the simplest
tested charge predicts much more scatter than the observers recorded.
Even giving it the smallest possible thermal noise leaves the
L2 measurements unusually close to the forecast. The result depends
on which combinations the apparatus reads and how the transfer
acts on them. [Measuring the transfer response](RECIPROCAL.md)
tests these two choices together.

[Eight settlements](manifest.json) · [Clock](CLOCK.md) ·
[Field calculation](thermal.py) · [Results](thermal.json) ·
[Joint measurement](joint_meter.py) · [Limits](joint_meter.json) ·
[Independent tests](test_thermal.py)

## Which records enter?

**1 · Repair and 2b · comparison.** Use the unchanged Spindle
settlements in the [archive](README.md#replay). After delivery,
observers 0 and 79 on L1, or 0 and 319 on L2, check the same active
packets. Count each once. Each origin counts its own active writes.
Pooling the eight independent runs tests the model. No home in
one run compares with another run.

Use the mesh, ordered contacts, the opening differences lo minus hi
and both endpoints' load changes as settings. A signed current
is the gain at the lower numbered end. No seed, simulator checkpoint,
electric average, measured loop or closing value enters the forecast.
The reader reconstructs the nonlinear mean by a calibrated computation
on the full network. A second implementation checks the result.
The analogue noise calculations use the ideal continuous detectors.
The archived numbers have finite precision.

**Three measurements per mode.** Use the [surface frame](../unison_loom/SURFACE.md)
with three dipole and five quadrupole components. Project the
opening average and closing value on the edge columns. Project
the oriented loop combination
$(2\Im\operatorname{tr}_3-3\Im\operatorname{tr}_2)/5$ on the
corner columns. For a column of mesh frequency $k$, let $\alpha$
be 13/25 times the squared Euclidean norm of its corner column.
At step $h=1/3$ the forecasts and calibrated error variances are

| Reading | Mean | Variance |
|---|---|---:|
| Opening | $P$ | 3 |
| Loop | $G=kX+m$ | $3\alpha$ |
| Closing | $P'=P+J-hkG$ | 3 |

Then $X'=X+hP'$. The initial means are the projected first
difference divided by $\sqrt{12}$ and zero. $J$ is the projected
current. The [calculated polarization](../unison_loom/surface_forecast.py)
$m$ is the predicted nonlinear loop mean minus $kX$ on the reference
trajectory. This supplies the nonlinear physics to the small oscillator.
It cannot demonstrate an autonomous field equation.

Score the first 24 writes or earlier stop, the existing numerical
replay window. Of 3,672 withheld reports, 2,304 are from L2. The
sum of squared standardized residuals is 3,650.32. The upper tail
is 0.597 under independent unit Gaussian errors. The
[full-length impulse check](#a-check-without-a-loop-forecast)
does not extrapolate the numerical replay.

## What sets the quantum of action?

Use the [Loom action](../unison_loom/ACTION.md) with its calibrated
equal block weights. The [gauge paper](../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L820)
distinguishes the choice of metric from the Lie algebra.
For the central link coordinate $x$ one has
$\det U_3=e^{ix}$ and $\beta(U)=x/6$ on a lift.
**Extra requirement for this test.** Demand that the scalar source
phase $\exp(i f\beta/\kappa)$ for integer transfer $f$ be
single valued under independent changes of lift. Unit transfers
occur in every archive. A shift $x\mapsto x+2\pi$ then forces
$q=1/(6\kappa)$ to be a positive integer. Conversely
$(\det U_3)^{q f}$ implements that phase. The choice $q=1$ is
the primitive character. The classical variation alone allows
arbitrary positive $\kappa$.

The phases on the two exchanged hands under opposite central
transports have combined exponents $0,\pm5/6$. These operations
alone do not implement the scalar character for a unit current.
The experiment measures no absolute phase of that character.
Spindle specifies neither a value of $q$ nor this lift requirement.
Here $\kappa$ denotes action, distinct from the clock conversion
in the [sky calculation](SHELL.md).

## Which angular frequency?

Take the positive sampled angle $\theta=2\arcsin(k/6)$.
In the [local Klein–Gordon interpolation](../unison_loom/RELATIVITY.md),
put the two angular frequencies on the [assumed shell](SHELL.md)
with $a=r/P_{\rm period}=\sqrt{6\sqrt3 F/(16\pi)}$ for $F$ homes.
The difference of $\ell(\ell+1)$ between the two bands is four.
Thus the speed in light units is $a\sqrt{(\theta_2^2-\theta_1^2)/4}$.

| Layout | Principal speed | Add one turn to both | Add one only to the upper band |
|---|---:|---:|---:|
| L1 | 0.919 | 3.548 | 13.907 |
| L2 | 0.978 | 5.157 | 26.748 |

For positive energy the calibrated positive off-diagonal step
fixes the sign of the sine. With real canonical rescaling the
remaining positive lifts add nonnegative whole turns. More turns
on the lower band give negative speed squared. Equal positive
turns or more turns on the upper band give at least the displayed
superluminal values. This selects the principal angles **within**
that local interpretation and area calibration. It leaves other
dispersion laws, nonlocal readings and different length scales open.

## Measuring the thermal noise

Follow the [hand convention](../unison_loom/MODULAR_CLOCK.md) with
Spindle's supplied reference proportional to $3^{-G_{\rm hand}}$.
One local write gives modular increment $u=X_{\rm hand}/\log 3$.
Assume that the free angular oscillator shares this increment and
that it opens in its displaced quiet thermal preparation. Neither
condition follows just from the observed sign frequency.

In the [canonical convention](../unison_loom/QUANTUM_SURFACE.md)
$[X,P]=6i\kappa$. The invariant covariance per unit vacuum action is

$$
Q=\frac{3}{k\sqrt{1-k^2/36}}
\begin{pmatrix}1&k^2/6\\ k^2/6&k^2\end{pmatrix}.
$$

Its determinant is nine. In coordinates divided by its Cholesky
factor the commutator is $2i\kappa$. The quiet reference
proportional to $\exp(-\theta N/u)$ has geometric occupation weights
with mean $1/(\exp(\theta/u)-1)$. Thus each quiet coordinate has
variance $\nu=\kappa\coth(\theta/(2u))$. Only the reference and
free rotation enter this modular statement. Drives, measurement
and reset are separate operations.

Let $r$ be the standardized reports minus their predicted means
in the same units. The [response matrices](../unison_loom/quantum_surface.py)
$U,V$ propagate respectively the two opening coordinates and
the successive probe kicks per unit action. Write
$L=(U^TU)^{-1}U^T$, $\widehat z=Lr$. The two estimates per mode
retain the full quiet fluctuation since $LU=I$. With independent
additional disturbances, the probability of a small ball after
division by $\sqrt\nu$ is bounded above by the centred Gaussian
probability. Condition on every added displacement, rotate it onto
one axis and integrate symmetric sections of the ball. Each
section has largest probability at zero displacement.

On L2 the resulting lower-tail test has 64 coordinates.
Using $\coth t\ge 1/t$ gives the necessary bound at tail 0.025

$$
u/q\ \le\
\frac{\sum 3\theta\|\widehat z\|^2}{\chi^2_{64,0.025}}
=0.0221253\ \text{(rounded up)}.
$$

For specified independent minimum-uncertainty Gaussian pointers,
the full standardized covariance is
$I+\nu UU^T+\kappa^2 VV^T$. Test the projected covariance including
both pointer terms. The distinction matters.

| L2 calibration | Primitive lower tail from quiet noise alone | Minimum integer q surviving that check | Minimum q with specified pointers |
|---|---:|---:|---:|
| Vacuum limit | $6.18\times10^{-17}$ | 5 | 136 |
| Ordinary hand | $1.28\times10^{-36}$ | 22 | 576 |
| At least one full turn | at most $1.8\times10^{-70}$ | 259 | 6,765 |

The opening alone allows $u$ up to 1.473 at $q=1$.
The other angular reports supply the stronger test. For the ordinary
turn the 7,425 L2 signs through write 52 or earlier stop leave
$0.47159<u<0.48024$ by [covering](profile.py) the whole turn
with the likelihood cutoff 1/40 of the fixed nominal prediction.
Under a specified sign law the chance of losing by that factor is
at most 1/40 by the likelihood-ratio expectation. Combining the
two 0.025 tests costs at most 0.05 for this fixed comparison.
Extra hand turns have their own [ambiguity](WINDING.md).
These are exploratory checks on reused histories.

### A check without a loop forecast

Across all 420 active writes subtract the running sum of
$J-hkG_{\rm measured}$ from the electric reports, ending just before
or just after each transfer as appropriate. A weighted average with
weights summing to one retains the same opening momentum. Use the
[known covariance of the accumulated meter noise](../unison_loom/quantum_surface.py)
to choose the weights. With independent quiet openings this gives
$u/q\le0.15374$ on L2 and an ordinary primitive lower tail
$7.36\times10^{-8}$. The weaker bound tolerates an arbitrary
external magnetic drive. The [transfer test](RECIPROCAL.md) instead
eliminates both the opening momentum and the drive.

## What if the detector changes?

**A density bound.** Suppose the pair of estimates per mode is a
[covariant phase-space measurement](https://arxiv.org/abs/1204.3188).
With $m$ modes its density is the overlap with a displaced
trace-one seed divided by $(4\pi\kappa)^m$. The overlap is at most
one, even for entangled or non-Gaussian inputs. Multiplying by the
volume $\pi^m R^{2m}/m!$ of the observed ball bounds its probability.
The four L2 runs give $m=32$, $R^2=1.525108$ and at most
$1.204\times10^{-24}$ at primitive action. This requires unit
displacement gain and covariance of the read.

**Exact matching for a chosen duration.** For a
[Gaussian joint read](https://arxiv.org/abs/2007.02340), let $a\le b$
be the eigenvalues of $B=(U^TU)^{-1}$. Matching native independent
unit errors requires seed covariance $B-\nu I$ to be positive
with determinant at least $\kappa^2$. It suffices in this class.
Measure the opening pair once, map the result through $U$, then
add independent Gaussian noise of covariance $I-UL$.
With $c=\coth(\theta/(2u))$ the constraint is

$$
q\ge\frac{c(a+b)+\sqrt{c^2(a-b)^2+4ab}}{12ab}.
$$

At the ordinary calibration this requires power 40 at 25 writes
on L1 and 208 at 165 on L2. Power 208 already fails at 166 on L2.
This constructed joint apparatus can depend on the horizon.
The numbers answer a different question from the fixed pointer
test. There is no measured implementation of this apparatus.

**1 · Duration control.** After write 4 of L2-6093 the records give
23 vacancies and 21 doubles with no adjacent opposite pair.
Choosing 122 comparison bits to leave unequal loads in place
repeats that boundary. The [replay](joint_meter.py) checks both
legal layerings and the original settling suffix. Any finite
number of such repetitions has positive probability. The longer
histories are controls, not observations. Each undamped step
contributes a positive definite amount to $U^TU$ in rotating quiet
coordinates. Its smallest eigenvalue grows at least linearly.
Consequently no finite fixed power gives exact matching for
arbitrarily long legal records by this persistent joint read.

**Passive extraction.** Mix each mode with an independent thermal
copy on a lossless splitter and rescale the extracted signal to unit
gain. At the native noise level the required fractions for electric
and loop probes are

$$
\eta_P=\frac{k}{6q\cos(\theta/2)\tanh(\theta/(2u))},
\qquad \eta_G=\eta_P/\alpha.
$$

The retained mean is multiplied by $\sqrt{1-\eta}$ each time.
At the ordinary primitive calibration all fractions are possible
individually. [Propagating that loss](extraction.py) costs 1,253.8
log units on L1 and 1,936.6 on L2 against the native forecast.
Every history loses more than 50. Restoring the known means by
hand recovers the forecast. Reducing extraction tenfold or a
hundredfold at fixed report noise assumes a different action.
[Results by history](extraction.json) · [Paired alternative](PARTNER.md)
· [Reproduction commands](README.md#replay)
