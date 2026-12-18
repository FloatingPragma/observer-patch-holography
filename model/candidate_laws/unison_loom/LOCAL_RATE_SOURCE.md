# Can the same kinetic difference predict a local delay?

**The ordinary Loom action predicts the late readings better
than all 26 specified changes to the interaction.** The first
reports have little resolving power. Later reports are also
sensitive to tiny changes of preparation. A much smaller
delay suggested by a joint fit fails a test on a withheld
sphere. These results constrain one source and one timing
assignment. Other gravitational responses remain open.

[Plan](LOCAL_RATE_PLAN.md) · [Inverse](LOCAL_RATE_INVERSE.md)
· [First receipts](LOCAL_RATE.md) · [Measurements of the source](POLARITY_CLOCK.md)

## 1 · Fix the source before reading the test meters

Use the [eight complete histories](LOCAL_RATE.md#1--what-was-actually-delivered).
Retain the second-write comparison signs and load tuples of
each listener and its three neighbours and the three local
circulations recovered by version 4. Given these records,
compare the realized gains J with the allowed alternatives j.
Let y be the predicted central electricity after the force
with that write's gains set to zero. It uses the first opening
differences and earlier transfers. At each admitted listener i,
counting each incident seam once, form
\[
 S_i=\sum_e\frac{J_e^2-\mathbb E j_e^2}{12}
      +\sum_e\frac{(J_e-\mathbb E j_e)y_e}{6}.
\]
The [electric comparison](POLARITY_CLOCK.md) of the closing
at 2 and opening at 3 gives a multiplier of \(1.46\pm0.42\)
on L2, with one conditional standard error. Use the ledger
value of S for every forecast. The measured multiplier plays
no role in the predictor.

Use zero for unique gains and, as a trial convention, the
436 unclassified homes out of 1,600. This leaves 8 nonzero
terms on L1 and 39, 37, 50 and 10 on the four L2 histories.
Average S over all homes at each corner f, including zeros,
to obtain \(s_f\). This describes a retrospective comparison.
A local origin at the third write need not know the later
circulation information. No new operation is imposed on Loom.

## 2a · Change a single increment

For the third action update only, try relative period
\(h_f=\exp(-g s_f)\) and gauge normalization
\(m_f=\exp(-p s_f)\). Use the [two coefficients](LOCAL_RATE_INVERSE.md)
\(b_f=h_fm_f\) and \(d_{fk}=(h_f/m_f+h_k/m_k)/2\).
Keep the same recorded gains. There are 28 comparisons.

* Vary g alone at both signs of 1, 0.1, 0.01 and 0.001.
* At both signs of 1 and 0.01 use \(p=g\) or \(p=-g\)
  to vary only the kick or only the turn. Also try p
  alone at these values. For a different interpolation
  use p zero and \(d_e=\exp[-g(S_i+S_j)/2]\) with the
  two endpoint homes i and j.
* Compare \(g=\pm1/\theta\) to a change of one radian
  per kinetic unit in the [travelling hand](POLARITY_CLOCK.md).
  Here \(\theta=0.5253441\) radians per active increment
  comes from L1. This matches fractional rates to first order
  before spatial averaging. The hand advances before the
  third contacts. Whether it times the same physical interval
  as the kick and turn remains open.
* Keep both coefficients fixed and round the first pulses
  to 16 or 24 fractional bits.

### Which change could observers have seen?

Given the opening differences and transfer ledger, score
the opening averages, electric closings and four real loop
components. Use one copy of each, with independent Gaussian
noise of variance three under the instrument model. Stop
at label 60 or the end of active repair. On L2 the four
limits are 60, 60, 60 and 44. The ordinary sum of squared
standardized residuals is 361602.67 for 360192 components,
upper tail 0.0484. Retain this mild excess. Two solvers
agree on the means within \(1.35\times10^{-7}\).

Write \(u=\mu_{\rm trial}-\mu_{\rm ordinary}\),
\(D=\|u\|/\sqrt3\) and
\(r=(y_{\rm observed}-\mu_{\rm ordinary})^\top u/3\).
The log likelihood gain for ordinary Loom is \(D^2/2-r\)
in nats. Under the trial, \(Z=D-r/D\) is standard normal
for fixed predictions. The one-sided cutoff for the 28 L2
comparisons is 3.10. These are retrospective tests on
familiar histories. Other windows are descriptive. The
first window uses closing 3, opening 4 and the loops at 4.

| Trial | First Z | Z to 24 | Z to end of window | Ordinary gain in nats |
| --- | ---: | ---: | ---: | ---: |
| g = 1 | 0.48 | 10.38 | 153.68 | 11808.93 |
| g = −1 | −0.15 | 10.01 | 153.11 | 11720.78 |
| g = 0.1 | 0.33 | 1.06 | 112.68 | 6347.79 |
| g = 0.01 | 0.32 | 0.11 | 63.32 | 2004.31 |
| g = 0.001 | 0.32 | 0.01 | 27.33 | 373.52 |
| g = −0.001 | −0.31 | 0.01 | 26.41 | 348.27 |
| g = 1/θ | 0.62 | 17.40 | 164.55 | 13538.54 |
| Round to 16 bits | 1.52 | 0.52 | 51.55 | 1328.60 |
| Round to 24 bits | 0.61 | 0.41 | 1.36 | 0.91 |

For g equal to one the first separation D is only 0.167.
Even an optimal equal-odds decision succeeds about 53.3%
of the time. By the last window all 26 interaction trials
give Z at least 26.40. The rounding controls illustrate why
an exclusion between sampled coefficients would need its
own argument.

[Two solvers](local_rate_trial.py) · [All trials, homes 0 and 319 and shorter windows](local_rate_trial.json)

## 2b · Would a fitted delay predict another sphere?

Use five local derivatives at the ordinary calibration.
Alongside g and p allow one uniform log period shift and
one uniform log normalization shift at the third update
and a common log rescaling of the first pulses. Keep S
at its original calibration. Fit by least squares after
dividing by detector noise. Report conditional standard
errors of the linear approximation. Compare the result
with the full nonlinear recurrence.

| L2 records | Fitted g | Standard error |
| --- | ---: | ---: |
| First responses | −2.30 | 5.98 |
| Through 24 | 0.0289 | 0.1158 |
| Electric only | 0.0000520 | 0.0000489 |
| Loops only | 0.0000517 | 0.0000336 |
| All, shared calibration | 0.0000520 | 0.0000277 |
| Omit L2-6093 | 0.0000141 | 0.0000347 |
| Separate four other coefficients per settlement | −0.0000024 | 0.0000401 |

Fixing the four other coefficients at zero would give
a standard error of just 0.00000224. Fitting all five
together on the full panel gains 2.06 nats over ordinary
Loom, compared with the linear prediction of 2.10.
The two prediction vectors differ by 0.41 noise units.
Fitting electric meters and predicting loops gains 0.97
nat. In reverse the gain is 0.46. Training on the triplet
and predicting the doublet loses 10.98 nats. In reverse
the loss is 0.76.

Train the five coefficients on three spheres. Evaluate
the nonlinear prediction on the fourth without adjusting
anything there. A second comparison trains again with g
fixed to zero. Positive numbers favour the five-term
forecast. The last column gives the separate standardized
period score on that sphere at the ordinary setting after
projecting out the other four directions.

| Withheld | Gain over ordinary in nats | Gain over refit at zero in nats | Period score |
| --- | ---: | ---: | ---: |
| L2-6093 | −11.43 | 0.70 | −1.46 |
| L2-7093 | −1.32 | 0.58 | −0.11 |
| L2-8093 | −34.98 | −9.78 | 0.13 |
| L2-9093 | 0.08 | 0.05 | −0.60 |

For L2-8093 the training estimate of g is 0.000178.
The nonlinear forecast lies 27.10 noise units from
the extrapolated linear one. No single component carries
more than 6.5% of any sphere's projected information.
The overlapping training sets preclude treating these
as independent confirmations. The proposed small delay
does not predict the four settlements reliably.

[Derivatives](local_rate_fit.py) · [Fits](local_rate_fit.json)
· [Channel comparisons](local_rate_twin.json)
· [Omission test](local_rate_hold.py) · [Per-sphere results](local_rate_hold.json)

## What would count as gravity?

Consider the conditional description
\(ds^2=-N^2dt^2+B^2d\mathbf x^2\).
A null ray travels coordinate distance \(N\,dt/B\).
Identifying the action period with that distance in a
fixed spatial unit and interval is an extra hypothesis.
Even then the [inverse](LOCAL_RATE_INVERSE.md) recovers
only the ratio. Scaling N and B together preserves it.
A clock at rest would instead read \(N\,dt\).

In [Clocks, echoes and light](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
(prop:clock-echo-bearing), the weak static exterior of a
round pressureless source with Einstein response has
\(N=1-x,\ B=1+x\) at first order in \(x=G_NM/r\)
in isotropic coordinates with light speed one. The
predicted optical rate is \(1-2x\). Using this implication
requires the measured mass, radius, matched intervals and
exterior response. The signed local S has no established
conversion into x. A [modular phase](MODULAR_CLOCK.md)
on a travelling hand also needs an identification with
the proper time of the chosen frame.

A decisive test would identify the same reflector twice
in the records after release and predict its return times
on the receiver's calibrated clock. [Two existing continuations](IMPULSE_RADAR.md)
predict opposite changes in those readings while retaining
the present comparisons. No expansion rate or gravitational
coupling follows from this timing test.
