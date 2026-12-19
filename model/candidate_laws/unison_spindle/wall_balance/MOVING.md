# A prediction that survives a change of acceleration

**2a and 2b · Compare areas for observers moving in opposite
directions through the same station event.** With a two-band
conformal scalar as source and the angular geometry specified
below, the recorded meters require a directional difference
on 16 of 20 spheres. The conclusion holds for all the time
interpolations tested here. A single rest-frame area has a
different problem.

## A control that reverses the rest-frame prediction

The [analytic construction](COLLAR.md) uses an incoming free-wave
acceleration at each sample. The electric and loop readings test
values and first derivatives. Keep the same onset, angular gains,
Robin condition, gravitational equations, positive coupling and
clock. For any positive integer $N$ take a different analytic
trace

$$
f_\pm(t,x)=\exp\!\left(\pm\frac{1-\cos(2\pi Nt)}{20}\right)f(t,x).
$$

At integer labels the multiplier is one, its derivative is zero
and its second derivative in wall time $u=vt$ is
$\pm(2\pi N/v)^2/20$. This changes no input to the sampled
detectors. The traces change by at most 10.52% in relative
amplitude and agree at zeros. Each is entire in time. For any
finite list use a common sufficiently small positive coupling
in the local existence proof. The required interval of coupling
and the guaranteed radial width can become very small.

By the [small-ball formula](READINGS.md) the change in the
rest-frame coefficient of the leading deficit per unit coupling is

$$
\mathcal E_\pm-\mathcal E=\mp\frac{(2\pi N/v)^2}{60}f^2 .
$$

The [calculation](acceleration.py) includes the kinetic term,
using the conditional trajectory from the public contrast and
transactions. It compares predictions on the paired labels at
all 6,400 station histories. The baseline conditional means
give positive time-averaged coefficients everywhere. Direct
noise bounds resolve the baseline sign at 3,816 stations.
These two counts answer different questions.

| Cycles per write $N$ | Station histories with negative mean using $f_+$ | Of these, baseline sign resolved by the meters |
|---:|---:|---:|
| 1, 2, 4 or 8 | 0 | 0 |
| 16 | 67 | 1 |
| 32 | 807 | 143 |
| 64 | 1,972 | 481 |
| 128 | 3,465 | 1,362 |
| 256 | 5,129 | 2,614 |

With $f_-$ all remain positive. The [largest ratio](acceleration.json)
of time-averaged $\mathcal E$ to time-averaged $f^2$ is 20,570.30
rounded, below the shift factor 23,840.08 for $N=1024$.
Thus one common alternative reverses all signs by the formula.
This last example follows from the measured trajectories after
the planned grid. It is an extreme high-frequency control.
It demonstrates freedom when no frequency bound is supplied.
It gives no evidence for such rapid motion. An independent
measurement of time acceleration or a dynamical bound on the
allowed interpolation could change this conclusion.

## Eliminate time acceleration from the comparison

At a station event take orthogonal unit angular directions
$e,v$ in the frame of $T$. Compare local geodesic balls at
fixed volume with unit timelike velocities $\sqrt{2}T\pm e$
and $\sqrt{2}T\pm v$. For each take the leading area deficit
divided by $4\pi L^4/15$, where $L$ is the flat reference
radius. Average opposite signs and subtract the $v$ average
from the $e$ average. By the [area lemma](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2535)
the result is $G_{ee}-G_{vv}=R_{ee}-R_{vv}$. Rotate both axes
by 45 degrees and repeat to get $2R_{ev}$. The reference term,
energy and currents cancel. [Lean](Balance.lean) checks the
finite cancellations. The eight moving frames here extract two
components. They do not determine the full Einstein tensor.

Under the [same-source equation](SOURCE.md) with shear-free
angular cuts and $0<F\le1$, write $x=D_e f$, $y=D_v f$,
$h=D^2_{ee}f-D^2_{vv}f$, $k=2D^2_{ev}f$ on the unit sphere.
Let $D$ in the following display denote the **pair** of area
differences just defined. Then

$$
\frac{F}{g}D=\frac13\left(2(x^2-y^2,2xy)-f(h,k)\right).
$$

Time acceleration does not enter. The same pair follows from
opposite null pencils with matched initial optical data. Even
if extrinsic shear is allowed at positive coupling, the leading
coefficient at zero coupling still uses this expression when
the family is smooth and the limiting wall is the standard
round cylinder in flat space. The extra Hessian terms then
vanish in that limit. A different source or a wall with
unconstrained shear at zero could give another answer.

For each station average the **length** of this pair over
paired labels. The triangle inequality and Cauchy–Schwarz give

$$
\frac{\overline{|D|}}{g}\ge
\frac{2\overline{x^2+y^2}-
\sqrt{\overline{f^2}\ \overline{h^2+k^2}}}{3}.
$$

Only angular projections of the two electric meters enter this
lower bound. In particular the acceleration control leaves it
unchanged. The leading [volume comparison](VOLUME.md) at the
sampled labels is unchanged too.

## Local tests on the delivered reports

The [reader](boosts.py) applies five linear forms to the eight
electric coordinates at each label. They are orthogonal with
equal lengths within each pair. For $a^2=3c_1,b^2=5c_2$ in
the [meter calibration](READINGS.md), the squared row lengths
for the three groups are $a^2+b^2$, $a^2+3b^2$ and $12b^2$.
Divide the measured sums of squares by the corresponding
length squared and by the error variance 1.5. Invert the
noncentral distributions with $n,2n,2n$ degrees of freedom for
$n$ paired labels. Use upper limits on the value and Hessian
powers and a lower limit on gradient power, with one-sided tail
$0.01/(6400\cdot3)$. Calibration and source errors are outside
this simultaneous 99% detector calculation.

[The results](boosts.json) give a positive lower bound at
**794 station histories on 16 spheres**, including 373 on the
four fresh spheres. The remaining 5,606 are inconclusive. At
each station the full conditional trajectory passes the lower
bound. [A second calculation](independent.py) uses an edge
singular value decomposition, Legendre kernels and the power
remaining after projecting away the degree-two value and its
gradient. It reproduces [every classification](independent.json).

| History | Stations with positive bound | Bound at home 0 | Bound at home 319 |
|---|---:|---:|---:|
| L2-730100 | 122 | 0.00845 | 0.00662 |
| L2-741123 | 13 | unresolved | unresolved |
| L2-741140 | 0 | unresolved | unresolved |
| L2-741171 | 187 | 0.04501 | 0.03703 |
| L2-741175 | 173 | 0.09765 | unresolved |

The table shows the older case where both named homes resolve
the sign and all fresh histories. Numbers are rounded and are
in the supplied wall units divided by coupling. An area or beam
response below the required value, with finite-size, calibration
and detector errors bounded tightly enough, would falsify this
combined interpretation. These data establish a source comparison.
The moving areas, coupling and OPH entropy balance still need
independent evidence on the same preparations.
