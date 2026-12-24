# Could the observers measure growth between writes?

**A fixed detector disagrees with all three trial travel times.**
Interpolating between readings leaves a discrepancy over seven
noise standard deviations for a steady chart and for both signs
of slow growth. The calibrated interaction predicts a discrepancy
in the measured direction.

**Even if the signal did repeat, the difference from slow growth
would be small.** With equal prior chances, a perfectly known
earlier signal and one concealed opening disclosed for timing,
the best possible success rate for distinguishing growth from
a steady chart is at most **55.41%** in the experiment below.
This is a conditional resolution calculation. It cannot estimate
the actual expansion rate.

[Measured histories](manifest.json) · [Local detectors](TWO_CENTRES.md)
· [Pairing whole writes](COMMON_READ.md) · [Fractional delays](fractional.py)
· [Results](fractional.json) · [Checks](test_centre_delay.py)
· [Interpolation bounds](Fringes.lean)

## 1 · Preparation and 2b · fixed clocks

Use the same 25 midpoint openings on each of L2-8093 and
L2-9093, one at a time. The receiver homes are 0 and 319. Use
their own 12 measured components per active write and the
[shared settings and calibration](TWO_CENTRES.md). The choices
are disclosed to orient the signals for the timing test.
The arm, the angular directions and the period per write
are those of the [round chart](COMMON_READ.md). The hand
reference supplies the modular increment $\pi/(6\log3)$.
Its conversion to optical time and the relative zero of the
two clocks are assumptions here.

Set label 0 at each home's first write for this calculation.
Let $d$ be the absolute projected displacement in periods and
$a,b$ be the predicted earlier and later receivers for the
given direction. For a label $t$ at $b$, the proposed earlier
date $s_h(t)$ at $a$ satisfies

$$
\eta_h(t)-\eta_h(s_h(t))=d,\qquad
s_h(t)=t-\frac{\log(1+hd\,e^{ht})}{h},
\qquad s_0(t)=t-d .
$$

Here $\eta_h(t)=(1-e^{-ht})/h$ with $\eta_0(t)=t$.
Use $h=0,+0.0001,-0.0001$ per trial period. Keep the same
late labels in every comparison, requiring the earlier date
to fall in $[0,43]$ for **all** three rates. This leaves 939
terms on each settlement. We assume linear interpolation of
means in the earlier receiver's own labels. The interpolation
matrix is $W_h(t,k)=\max(1-|s_h(t)-k|,0)$.

## 2a · What did each detector record?

Use the [signed projection](TWO_CENTRES.md#2b--can-a-projected-displacement-predict-the-other-home)
$x$ of the measured loops. The axis is fixed per question
and local write before choosing the chart. It rejects the
common part of the two forecasts. For each opening form
the residual $R=x_b-W_h x_a$ on the retained dates. Exact
translation at equal gain requires zero mean for $R$. Use
the same expression on the conditional mean forecasts from
the calibrated repair to make a vector $v$. This direction
depends on the disclosed settings and detector calibration.
It never uses the measured loop values.

Sum $v^T R$ over questions. Collect the coefficients $c$ on
the original quadratures **before** computing any variance.
Reused meters can otherwise be counted as independent. The
noise standard deviation is $\sigma=\sqrt3\|c\|$. Under the
translation hypothesis the sum divided by $\sigma$ is standard
normal, conditional on the settings. The calibrated interaction
instead predicts $\sum\|v\|^2/\sigma$. On a separate control
rotate the final coefficients in adjacent pairs by a quarter
turn and subtract the calibrated mean of that rotated reading.
This preserves variance and makes the control noise independent
of the first score.

| Chart | Measured score | Interaction prediction | Rotated residual | Largest time change from steady |
|---|---:|---:|---:|---:|
| Steady | 7.246 | 5.466 | 0.921 | 0 |
| Growing | 7.225 | 5.461 | 0.922 | 0.04485 |
| Contracting | 7.265 | 5.472 | 0.921 | 0.04474 |

For the growing chart alone the scores are 4.88 on 8093
and 5.35 on 9093 when standardized separately. The three
rows share readings and have nearly the same weights.
They cannot count as independent detections. The scores
test the whole translated signal model on familiar histories.
A different detector, a different rate, intervening sources,
an amplitude change, dispersion or a different clock calibration
could change the conclusion.

## 2a · How much can one opening tell us about the rate?

Grant an ideal receiver the complete earlier mean profile and
suppose exact translation **does** hold. Keep one question and
the same earlier detector under both proposed rates. Allow any
unit linear projection at each earlier write of the twelve
centred quadratures divided by $\sqrt3$. For the two candidate
mean forecasts $p_1,p_0$, put

$$
m_k=(p_{1,k}-p_{0,k})/\sqrt{12},\qquad
|f_k|\le \|m_k\|.
$$

Here $f$ is the signed earlier mean of this detector after
centring at the midpoint. Assume one unit Gaussian error per
late reading, independently, with the mean given by $W_h f$.
These are alternative models for a single matched scalar
signal. The alternative models agree about the earlier
record. The late means have separation bounded by

$$
D=\|(W_h-W_0) f\|
\le \left[\sum_t\left(\sum_k |(W_h-W_0)_{tk}|\,\|m_k\|\right)^2\right]^{1/2}.
$$

This is the triangle inequality at each date followed by a
sum of squares. On the growing chart all the earlier dates
remain in the same adjacent intervals as their steady
counterparts. The two changed weights have opposite signs.
The alternating profile $f_k=(-1)^k\|m_k\|$ attains this
bound on all dates at once. A unit axis along the signed
mean difference with alternating orientation realizes it.
Use any unit axis at zero. This is an optimum for the
idealized experiment, giving the detector even this deliberate
modulation. The [Lean results](Fringes.lean) check the
pointwise bound and equality for opposite signs.
For contraction one direction crosses a boundary. We retain
the upper bound there.

For equal prior probabilities, the best decision takes the
larger of the two likelihoods. Project along the difference of
the two means about their midpoint. The two laws on this axis
have unit variance and means $\pm D/2$. Thus its success
probability is $\Phi(D/2)$ with $\Phi$ the standard normal
distribution function. When $D=0$ the laws coincide.

| Alternative to steady | Largest bound on $D$ | Largest bound on success | Median bound |
|---|---:|---:|---:|
| Growing | 0.27172 | 55.41% | 52.53% |
| Contracting | 0.27123 | 55.40% | 52.53% |

The maxima occur at opening 15 on 9093. These are limits
for one question with the disclosed sign, unit gain, a
piecewise linear earlier mean and the stated aperture.
They do not bound a joint experiment on repeated independent
launches, a detector that measures continuously between
writes, or a clock that retains optical phase. The
[checks](test_centre_delay.py) invert the optical clock
separately, interpolate individual readings, recompute the
noise on the original meters and attain the growing bound
by the alternating detector.

## Which premise is still open?

The [common scalar calibration](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2093)
needs a gain-preserving change of centre on the same current.
These results exclude identifying that current with the tested
projection translated on these three charts. They leave open
a phase-preserving signal with independent emission and return
marks on the hands. Neither a growing set of delivered reports
nor agreement on the opening establishes growth of distance
between freely moving observers.
