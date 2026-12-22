# Do both loop meters require four time patterns?

**One does under both tested electrical calibrations. The other
remains undecided.** On a new random L2 Thread sphere, the
two-component trace rules out three common real patterns in each
test. The three-component trace misses the preset cutoff in both.
The surface prediction fits both sets of projected readings.

[Plan](FRAME_PLAN.md) · [Settlement](frame/manifest.json) ·
[Locked predictions](frame/forecast.json) · [Answers](frame/answers.npy)
· [All six scores](frame/results.json) · [Numerical checks](frame/guard.json)
· [Earlier experiment](WAVE.md) · [Replay](REPLAY.md)

## 1 · 2b · Replication on a different start

L2-1602002 settled from ordinary random initialization after
60 active writes. Home 0 sealed at 84 and home 319 at 82.
Both received the same active records. The [runner](frame_run.py)
checked the Collider and an opposite legal order. Regeneration
matched the full archive byte for byte. The first eleven reports
from each origin are on its own clock, with reference interval
$\pi/(6\log3)$. Equal write numbers align the experiment.
We use one receiver's copy.

The plan preceded the run. The [prediction code](frame.py),
first readings and forecasts were fixed in `43de1a13b`
before revealing the loop answers for analysis. Each trace
has a real and imaginary reading at 162 corners. Test them
as two separate matrices, each with 324 rows and 11 columns.
The forecast uses the first offer differences and the measured
transfers from the [ordered contact records](frame/contacts.json).
The instrument precision and surface evolution are given.
Use the same conditional independent Gaussian loop noise as
in the [first experiment](WAVE.md).

## 2a · Six comparisons

The threshold is $0.01/6=0.001667$ in each comparison.
Surface columns show squared errors on 16 degrees of freedom
and their upper tails. The last two columns show lower bounds
on the fourth projected singular value in noise units and the
corresponding upper bounds on the rank-three tail. Each test
of rank allows a free constant and three arbitrary common
time series with free signed amplitudes at every real detector.

| Trace | Surface error | Surface tail | Additive electrical correction | Electrical phase correction |
| --- | ---: | ---: | ---: | ---: |
| Three-component | 21.377 | 0.164 | 3.923 · 0.00396 | 3.746 · 0.00720 |
| Two-component | 19.948 | 0.223 | 6.790 · 2.35 × 10⁻⁹ | 6.907 · 1.09 × 10⁻⁹ |

Each calculation removes each real row's mean over time,
divides by $\sqrt3$, and uses four orthonormal directions
on each side picked from the surface forecast after the stated
correction. If the projected mean has rank at most three,
some fixed unit right direction has zero mean. The squared
norm in that direction has four chi-square degrees of freedom.
The square of the smallest singular value is at most that norm
squared. The bound holds for every member of the specified
conditional family. A missed cutoff leaves the rival open.

### What can the electrical subtraction absorb?

Let D be the complex loop pattern from the initial turns and all
measured transfers with the force from neighbouring loops omitted.
For the first rival allow **any complex mixing of D's eleven time
columns**, common to the corners. This includes any common complex
gain varying with time. Remove all 22 real spatial directions
given by the columns of D and iD before choosing the four axes.
In these records the least singular values of this design exceed
0.63 in both meters.

The [second calculation](frame_guard.py) uses the other endpoints
and a closed formula for D. It compares a QR projection to the
singular vectors. For measured centred and scaled Y, numerical
left axes L, electrical columns B and exact projector P onto
their span, the perturbation from replacing L by $L(I-P)$
is at most $\|LB\|_2\|Y\|_F/\sigma_{\min}(B)$.
Both estimates are below $10^{-11}$. Subtracting even
$10^{-8}$ from the reported minima leaves the decisions unchanged.
This numerical check places no upper limit on the nuisance gain.

### What if the local phase is wrong?

The second rival permits an unknown common phase increment
per unit of recorded electrical circulation, separately in
each trace. Compute integer J by summing the oriented edge
gains on writes s before t, weighted by t−s, around each corner.
Undo $\exp(i\theta J)$ on the readings and the forecast before
centring. This includes the natural values $1/9$ and $-1/6$,
zero, and every other value modulo $2\pi$.

For each of 8,192 equally spaced angles choose axes from the
correspondingly rotated prediction. For any true angle choose
the nearest grid point **and keep its axes fixed**. On those
axes the change of the smallest singular value is bounded by

$$
 \frac{\pi}{8192\sqrt3}\|J\odot Y_{\rm raw}\|_F ,
$$

since rotation by a small angle changes a complex value by at
most its modulus times the absolute angle. The centring and
orthogonal projections are contractions. Subtract this bound
from the minimum over the grid and clip at zero. For each fixed
true angle the result lies below the statistic using its actual
rotation with the nearest point's axes. This yields the same
four-degree upper bound. The corrections were 0.344 and 0.305.

### Meaning and limits

Conjugating each closed loop by a change of its port basis
preserves its trace. A fixed invertible change of coordinates
on the rows of a residual preserves its rank. With a
nonorthogonal change one must also transform the noise model.
The two electrical corrections are separate rivals. Their
joint use, arbitrary gains for every corner, time-varying
local bases, signal delays and alternative noise feedback
remain outside these comparisons.

These are constraints on an observer's description of the
measurements. Four independent time patterns in this test
can arise entirely from the surface interaction. There is
no identification of a spatial dimension, four particles,
a quantum continuum or a gravitational field from that count.
