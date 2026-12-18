# Does the response require another uniform restoring term?

**2a · A force test on Unison Arc.** The receivers can estimate the
pin's kick without assuming that it equals the drift. The driven
records at levels 2 through 4 resolve a restoring response. They
allow the pin alone. Unison Arc is the reference law. The final law
has not been found.

[Reader](resonance.py) · [Results and commitments](resonance.json) ·
[Tests](test_resonance.py) · [Earlier uniform test](RESTORING.md)

## Which records enter

Use [separate settlements](STANDARDS.md) to calibrate the side map
$C$ and pin drift $a$ from the first two pulses at each level.
Keep the drift equations, contact symmetries and noise assumptions
there. Allow an unknown coefficient $b$ for the two pin half kicks
together. Test the two other pulse records and the two quiet records
separately. Home 0 and the last home on each level compare each
original active history once after delivery. Use the complete
histories through settlement. Pulse and quiet runs with the same
seed share disturbances. No subtraction or independence between
those runs enters the force test.

Assume that a fixed positive vector $v$ cancels each side and is
constant within each corner label. This includes side kicks, transfer
impulses and side recoils in the range of $C^T$. On a side with
coefficients $(c_i,-c_j)$ this requires $v_j/v_i=c_i/c_j$.
For each direction use the upper limit on the numerator divided by
the lower limit on the denominator. The log bounds add along paths.
Take their shortest paths between all labels. A negative cycle
rejects the cancellation hypothesis up to numerical tolerance.
Set one label weight to one, choosing a label with the smallest worst
round trip bound. Exponentiate both directions of the path bounds
to get a box $|v-w|\le e$ on the label weights. This uses the
observed drift calibration in place of supplied areas.

## Independent noise controls in one delivery

At each of the $T-1$ boundaries use the preceding rate minus the next,
adding back any recorded drive at that next opening. Also take the
mean of the preceding closing and next opening pins. Sum each over
corners sharing a label and project in time onto the orthonormal
sines $\sqrt{2/T}\sin(\pi jt/T)$. Write $y_j,x_j$ for the resulting
rate and pin rows.

At the true $v,b$ the residual $R_j=(y_j-bx_j)v$ cancels all
inherited motion. As in the [uniform calculation](RESTORING.md),
the rate error difference has the tridiagonal covariance diagonalized
by these sines. The pin imprecision and recoil terms are white.
Conditional on allocation and stop, the residuals are independent
centred normals with variances

$$
 A f_j^2+B,\qquad f_j=2\sin(\pi j/(2T)),\qquad A>0,\quad B\ge0.
$$

The scale of $v$ enters both constants. Their values can remain
unknown. Choose band $k$ nearest the angle $2\arcsin(\hat a/2)$
from the independent calibration, restricted to $1,\ldots,T-1$.
This choice concentrates sensitivity near the pin prediction.
The coverage argument holds for any choice made from that calibration
and $T$.

For a set of $n$ other bands put $d_j=\max(1,f_k/f_j)$.
Then $\mathrm{Var}(d_jR_j)\ge\mathrm{Var}(R_k)$. Dividing all rows
by their own standard deviations gives independent standard normals.
Replacing each control standard deviation by the smaller target
standard deviation can only decrease the control norm. Thus with
probability at least $1-\alpha$,

$$
 |R_k|\le c\|(d_jR_j)_{j\ne k}\|,\qquad
 c=t_{n,1-\alpha/2}/\sqrt n
$$

on the chosen control set. Use all other bands and, separately, the
nearest 12 or all available if fewer, breaking equal distances in
favour of the lower index. Distant bands can carry large rate errors.
The argument never conditions on the measured pin sequence.

## Inverting the comparison

For either set define

$$
 D(z)=|z_k|e+c\left\|\left(d_j(|z_jw|+|z_j|e)\right)_{j\ne k}\right\|.
$$

Absolute values on a row act entrywise. The true parameters satisfy
$|(y_k-bx_k)w|\le D(y-bx)$. Put $m=|x_kw|-D(x)$. If $m\le0$
record an unresolved comparison. Otherwise put $b_0=y_kw/(x_kw)$.
The triangle inequality then gives

$$
 |b-b_0|\le D(y-b_0 x)/m.
$$

Intersect the available intervals for one preparation and level.
For a nonnegative addition $\xi^2$ to the uniform second difference
coefficient $a^2$, the instrument equations imply
$\xi^2=ab-a^2$. The upper endpoint uses the largest admissible
$b$ and $a$ nearest $b/2$. The lower endpoint uses the smallest
$b$ and the smaller value of the quadratic at the two drift limits.
Retain empty intersections and uninformative comparisons.

Allocate 0.0025 to each of five calibrations and 0.0009375 to each
of 40 force comparisons. A union bound gives at least 95% simultaneous
coverage for this fixed procedure under the stated assumptions.
These are exploratory readings on public data. Analysis selection
and numerical roundoff are outside the bound.

## What changes with preparation

Levels 0 and 1 return no bound. Each pulse on levels 2 to 4
resolves the kick with all control bands. Using only the nearest
bands gives no bound for seeds 3803 and 3804. On level 4 both
sets work for both pulses. The table rounds outwards.

| Level | Drift $a$ | Kick $b$ with pulse | Upper $\xi$ with pulse | Upper $\xi$ without pulse |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 0.061466–0.061477 | 0.061436–0.061507 | 0.001554 | 0.17818 |
| 3 | 0.030731–0.030741 | 0.030720–0.030752 | 0.000776 | 0.07170 |
| 4 | 0.015366–0.015370 | 0.015366–0.015371 | 0.000256 | 0.03874 |

The quiet comparison alone permits zero kick on every level with
this reader. The [earlier quiet comparison](RESTORING.md) uses more
bands as targets, supplied scales and a supplied cancellation vector.
The driven test here has enough leverage to reject zero kick and a
doubling of the drift coefficient as the kick. Zero **additional**
response survives every test.

**2b · Clock interpretation.** For the uniform mean response the
measured product $ab$ sets $4\sin^2(\theta/2)$ per active interval.
This is the oscillator of one monitored scalar channel. A frequency
in that channel needs neither an extra mass term nor a persistent
charged excitation to explain it. Other channels, phase changes during
transport and an independent proper clock remain open.

## Replay

Use the [pulse and quiet archives](FLIGHT.md#replay) and run from
the repository root.

~~~sh
p=model.candidate_laws.unison.round_screen.spectra.identification
python -B -m "$p.resonance" ROOT resonance.json
~~~
