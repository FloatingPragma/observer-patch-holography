# Would the hand notice a journey through the interior?

**2b · There are two limits on inference.** Even the prescribed
straight chord differs little from the wall arc for these clocks.
If the trajectory between recorded contacts is unknown, there
are inward journeys of exactly the same proper duration as the
wall arc, even in the local gravitating solutions. The first
result is a bound on discrimination. The second is an equality
for a different class of trips.

## Compare two specified routes in a flat ball

Use the [latest layers in a full write](README.md) and keep
the angular settings, links and endpoint times fixed in both
descriptions. Assume proper duration affects the hand only by
the two given free turns. On an exchange compare a shortest
wall arc of length $d$ with a straight chord $c=2\sin(d/2)$,
each at constant speed during a slot of $s=1/k$ writes for $k$
layers. Here both trips are in the **flat comparison geometry**.
In particular a chord is a free timelike segment in this
example. The arc generally requires acceleration. No gravitational
extension to the chord depth is assumed.

[The calculation](depth.py) checks all 480 neighbour pairs with
interval arithmetic on the [chart Gram matrix](../dipole_clock/pair.py).
Every separation satisfies $0<d<0.186$ radians. The same faces
and oriented pairs are checked in all histories. The period is
$v>5.37$ in unit-wall light travel times and $10\le k\le17$.
The largest radial excursion of these chords is below 0.00433
wall radii. Rationalizing the square roots gives the extra
proper time in writes,

$$
0<\delta=\sqrt{s^2-(c/v)^2}-\sqrt{s^2-(d/v)^2}
\le \frac{0.186^4}{24(5.37)^2\sqrt{s^2-(0.186/5.37)^2}}
=:D_k .
$$

Indeed $d^2-c^2\le d^4/12$ from the cosine series. This bound
does not require any reading of gravitational acceleration.

## From all recorded moves to a bound on any sign test

Let $R$ be the spectral span of the two free turns and zero,
bounded by 1.40 for Spindle and 0.53 for Loom on the [signed
calibration](timing.py). Removing a global phase at the midpoint
of the spectrum, the difference of the two unitaries per trip
has operator norm at most $R D_k/2$. The other operations are
the same unitaries, including any prescribed pulse and link
orientations. A telescoping sum bounds the norm difference for
a hand making $m$ crossings before its sign by $m R D_k/2$
up to phase. The two outcomes are projections. The distance
between their vectors of square root probabilities is no larger
by the reverse triangle inequality in each subspace.

Conditional on the disclosed settings each sign is drawn
independently and either answer produces the same reset. The
[delivered paths](depth.json) check that every moving hand
is read in that write. Sum all its crossings **before** squaring.
For product distributions the squared distance between square
root probabilities is at most the sum of the individual squared
distances since the affinities multiply. By Cauchy–Schwarz,
total variation is at most this distance. Thus for any decision
on these signs,

$$
|\Pr_{\rm arc}(\text{yes})-\Pr_{\rm chord}(\text{yes})|
\le \frac{R}{2}\sqrt{\sum_k D_k^2\sum_{i:\,k_i=k} m_i^2}.
$$

A station without a move contributes zero. The same argument
works after the common probability clipping, which can be
implemented as moving the two Bernoulli angles into the same
closed interval. The bound assumes the stated ideal unitaries
and detector. It applies to the specified relative phases.
It need not hold with arbitrary extra whole turns or a
path-dependent coupling to the field.

| [100 matched histories](depth.json), per law | Signs | Hand crossings | Sum of squared counts | Spindle upper bound | Loom upper bound |
|---|---:|---:|---:|---:|---:|
| Through 48 or stop | 186,779 | 232,094 | 380,956 | 0.010284 | 0.003894 |
| Every active write | 247,071 | 308,284 | 507,922 | 0.012007 | 0.004546 |

The code rounds the bounds upward with rational arithmetic.
The second line uses 10,021 active labels across runs. It needs
only the transaction words and masks for the bound, without
extrapolating a numerical link replay beyond the tested prefix.
The full archive is far less discriminating here than for
[which reset count enters the phase](README.md). The small
upper bound concerns the difference in decision probabilities.
It is not a probability that an interior exists.

## Exact coincidence in the gravitating neighbourhood

Consider now the [two-sided local solution](../wall_balance/COLLAR.md)
on the four common gravity histories. Use the same clock,
timelike slot and nonzero arc length. Keep endpoints and
orientations fixed. The only effect of motion on the internal
hand during the slot is its free rotation by proper time.
In particular this assumption excludes an additional
path-dependent connection, an accelerometer and a sensor
away from the endpoints.

Parametrize the arc by wall time $u\in[0,L]$ with $L=vs$.
Let $r=d/L<1$. In the normal coordinate of the local solution
perturb the angular distance along this great circle to
$ru+p b(u)$ and the normal position to $z=-a w(u)$. Choose
smooth functions supported in the interior of the slot,
$b$ nonconstant, $w\ge0$ and positive somewhere. Write
$\tau(a,p)$ for the proper duration. Small perturbations are
timelike and stay in the neighbourhood. At $a=0$ the exact
induced metric gives

$$
\tau(0,p)=\int_0^L\sqrt{1-(r+p b'(u))^2}\,du .
$$

The first derivative in $p$ is zero at zero by the endpoints.
The second is $-\int_0^L b'(u)^2du/(1-r^2)^{3/2}<0$.
At $a=p=0$ the derivative in $a$ is

$$
\frac{\partial \tau}{\partial a}
=\int_0^L\frac{w(u) K_{ab}\dot y^a\dot y^b}{\sqrt{1-r^2}}\,du
$$

since $\partial_z h=2K$ and the normal speed enters quadratically.
At zero coupling the contraction is $r^2>0$. It stays positive
for sufficiently weak coupling by continuity. The implicit
function theorem therefore gives $a(p)$ with
$\tau(a(p),p)=\tau(0,0)$, $a(0)=a'(0)=0$ and $a''(0)>0$.
Small nonzero $p$ gives a genuine inward excursion. The support
can be chosen away from every pulse and link. There are only
finitely many segments, so one can choose a common sufficiently
small coupling for the argument.

Thus even a perfect endpoint clock could confuse a wall path
with an inward one when unobserved accelerations are allowed.
These are constructions of possible accelerated paths. To
infer depth requires further evidence such as a physically
specified release into free motion and an independent range,
or a measurement coupling to the path itself. No argument here
excludes a prediction from a complete OPH premise chain.
