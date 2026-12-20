# Do the eight angular channels oscillate together?

**A single time profile fails on both panels.** On the seven known
routes even a common frequency with freely chosen phases fails at the
1% threshold. The single-edge data leave that second question open.
Two profiles, one for each upper angular band, predict the tested
readings nearly as well as the complete paired response.

[Measured inputs and symmetry](TRIALITY.md) · [Reader](eight.py) ·
[Results](eight.json) · [Independent checks](test_eight.py)

## Why eight is an interesting comparison

In flat ten-dimensional type IIB string theory, light-cone gauge leaves
eight transverse coordinates on a 1+1D worldsheet
([Satoh, §2.1](https://arxiv.org/pdf/1112.5935#page=4)).
An M2 membrane in eleven dimensions has eight transverse scalars on
a 2+1D worldvolume
([Aharony, Gubser, Maldacena, Ooguri and Oz](https://arxiv.org/pdf/hep-th/9905111#page=186)).
Even those two different constructions share the count. Relay's eight
are angular directions in a measured response. The [finite rotation
test](TRIALITY.md) shows why the 60 proper rotations alone cannot
distinguish the vector and two spinor roles either. Here we ask what
the time dependence adds.

## 1 · Which readings enter?

Receiver 14 uses the agreed L0 deliveries after consent. Each origin's
active write carries the registered reference interval $\pi/(6\ln3)$.
Keep the first 25 closing electric readings of each edge, one copy
per origin edge and write. The analysis checks the entire settled
histories and their receiver seals before taking these intervals.
Contact words verify the first signed transfers and zero further gain
through 25. Later repairs and receipt times supply no oscillator ticks.

| Panel | Paired calibration arms | Separate scored histories |
|---|---:|---:|
| [Single edge](../exchange/BEARING_PLAN.md) | 48, two per launch edge | 256 |
| [Known route](PLAN.md) | 14, two per route | 56, eight per route |

The second panel includes the one-edge route and a detour. The 96
[blind route comparisons](README.md) are outside this score. We give
the reader the preparation and polarity. We use the positive minus
negative close divided by two on matched calibration arms. Common
meter errors cancel there. Each scored history contributes its own
noisy readings. The histories were already available for other tests.
This is a retrospective analysis.

## 2a · Separate angular rank from time rank

The [angular calibration](../exchange/DEPTH.md) recovers a corner
operator that agrees with $C^\top C$ for the oriented incidence
matrix $C$ built from the delivered diagram. A normalized eigenvector
$v$ of positive eigenvalue $\lambda$ gives one electric direction
$Cv/\sqrt\lambda$. Take the eight orthonormal directions for
$\lambda=6$ and $5+\sqrt5$, of multiplicity five and three.
The constant and the slow three are outside this test.

Project each set of 30 closes onto these directions, divide by
$\sqrt3$ for the registered meter noise and place the eight columns
for each preparation side by side. This gives a $25\times 8n$ data
matrix $X$. Use the same construction on the controls at the specified
launches and signs to make a prediction $M$. Conditional on the
settings, the tests use independent unit Gaussian closing errors on
the scored panel. The orthonormal projection preserves that noise law.
A common time profile means every column of the mean of $X$ is a
multiple of the same vector, even across preparations.

### How many time profiles?

Write $M=U\Sigma V^\top$. For $k=2,3$ form the $k$ by $k$ block
$Z=U_k^\top X V_k$ using the first $k$ directions from calibration.
If the mean has rank at most $k-1$, the mean block kills some fixed
unit vector $a$. Under this hypothesis $Za$ is standard Gaussian
in $k$ dimensions. Since $\sigma_{\min}(Z)\le\|Za\|$, the upper
$\chi^2_k$ tail at $\sigma_{\min}(Z)^2$ is conservative. No search
over directions in the scored noise is needed.

| Panel | First three calibration singular values | Rank ≤ 1 tail | Rank ≤ 2 tail |
|---|---|---:|---:|
| Single edge | 15.55, 11.27, below $10^{-12}$ | $4.14\times10^{-23}$ | Unidentified |
| Known route | 17.78, 12.23, 0.809 | $1.17\times10^{-32}$ | 0.995 |

A calibration singular value below $10^{-8}$ supplies no stable
direction. Even the third route direction has amplitude below one
noise standard deviation in its projected entry. The rank-two test
has little sensitivity to an effect of that size.

### Can two profiles be two phases of one frequency?

For one undamped frequency $\omega$, arbitrary sine and cosine
amplitudes in every column still give a common recurrence for the
mean $F$. At lag $h$ let $A_h$ average the two samples $h$ writes on
either side and let $B_h$ select the corresponding central samples.
Then $A_h F=y B_h F$ with $y=\cos(h\omega)$. This comparison allows
both phases and assumes no extra constant offset, forcing or damping.

Use the Frobenius inner product over all entries. From calibration alone
take the part $r$ of $A_h M$ orthogonal to $B_h M$. Put
$p=A_h^\top r$ and $q=B_h^\top r$. For the true cosine under the
hypothesis,

$$
z_h(y)=\frac{\langle p-yq,X\rangle}{\|p-yq\|}
$$

has zero mean and unit Gaussian noise. Select $h$ from 1 through 12
by maximizing the minimum of this expression with $M$ in place of $X$.
Both calibrations select eight writes. Freeze the lag and minimize
$z_h(y)$ on the scored data over $[-1,1]$. The minimum cannot exceed
the statistic at the true cosine, so its one-sided standard normal
upper tail is conservative. The reader checks endpoints and any
interior stationary point. [Tests](test_eight.py) repeat the calculation
with explicit time-shift matrices and numerical minimization.

| Panel | Minimizing cosine | Minimum $z$ | Upper tail |
|---|---:|---:|---:|
| Single edge | +1 | 2.079 | 0.0188 |
| Known route | −1 | 3.326 | 0.000440 |

These are separate comparisons at 0.01. The extreme cosines are the
most favorable values for this contrast. Estimating frequencies would
require a separate fit. Two unrelated time profiles can violate the
recurrence even when their combined time rank is two.

### What predicts the noisy readings?

The table gives the log likelihood of the paired prediction minus that
of each rival, in nats. Positive values favor the paired prediction.
Every rival is fixed before comparison with the scored readings in
this calculation.

| Rival | Single edge | Known route |
|---|---:|---:|
| Zero signal | 166.69 | 249.62 |
| Best rank-one truncation of calibration | 50.58 | 73.05 |
| Best rank-two truncation of calibration | 0.00 | −0.47 |
| Two linear angular frequencies | −0.23 | 2.66 |
| One fitted time profile per angular band | 0.00 | 0.79 |

The linear comparison uses the [kick and drift profile](modes.py) at
0.92730 and 1.02676 radians per active write, with amplitudes from the
first calibrated close. The last comparison fits a scalar multiplier of
each band's first-close vector at each write, pooling its calibration
launches. Neither demands an independently measured length.

## 2b · Scope

The data resolve multiple temporal responses of the agreed electric
readings. They do not determine the dimension of a target spacetime,
establish transverse motion of an extended object or rule out a string
or membrane description. Many modes, interactions and different
boundary conditions can all change the temporal test. A stronger
comparison would use an independently ranged source and a measured
energy cost to predict a new spacing or polarization on held-out paths.
