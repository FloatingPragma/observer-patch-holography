# How much timing error can reconcile the two clocks?

**The best uniform extra tolerance for two inertial clocks on
1503001 is $401/205$ of a write with closed bins. On 1513001
it lies between $5714/3811$ and $3/2$.** The gap on the latter
is $5/7622$ of a write. These are exact bounds on an interpretation
of two reported chains. They measure no physical delay.

The Universes team proposed the convexity test and the eight
triples. This follow-up independently certifies their optimality
for that test and gives explicit joint upper bounds.
[Station histories](RADAR.md) · [Integer check](tolerance.py) ·
[Witnesses and fits](tolerance.json) · [Tests](test_times.py)

## 2b · A necessary tolerance in any spatial dimension

Use the same bounded active closes at homes 0 and 1279 as in
the [reciprocal comparison](stations.json). Each home can set
its own zero and constant proper interval. Test whether both
are inertial in flat spacetime and every absence of a contact
path means spacelike separation. Allow extra tolerance $h$
on each side of the two unit-width light-time bins,
$p-h\le P\le p+1+h$ and $f-1-h\le F\le f+h$.
The remote label itself stays fixed. These closed bins relax
the original strict endpoint tests.

In the reference rest frame the remote time and position are
affine in its label $i$. Its distance, the norm of an affine
vector, is convex. Thus $F=t+r$ and $-P=r-t$ are convex.
For either $y=f$ or $y=-p$, at every triple $i<j<k$,

$$
 E=y_j-\frac{(k-j)y_i+(j-i)y_k}{k-i}\le 1+2h.
$$

For example home 0 on 1503001 finds first descendants
28, 39 and 43 of home 1279's closes 20, 27 and 35.
The middle reading is four above the endpoint interpolation.
This triple alone requires $h\ge3/2$.

| Start | Reference | Required by $-p$ | Required by $f$ |
|---|---:|---:|---:|
| 1503001 | 0 | 401/207 | 3/2 |
| 1503001 | 1279 | 3/2 | 401/205 |
| 1513001 | 0 | 2857/1906 | 1 |
| 1513001 | 1279 | 1 | 5714/3811 |

Each claimed largest gap $E_*$ is attained at a listed triple.
To certify that none is larger, at each interior index $m$
find a straight line through $(m,y_m-E_*)$ below **all** the
data. Every chord crossing $m$ is therefore at least that high.
The [check](tolerance.py) nominates a slope numerically, then
verifies every inequality by integer cross products after
clearing denominators. A wrong candidate fails the certificate.
This argument needs no assumption of independent samples.

## 2a · One moving clock realizes the first bound

Write $F_0$ for arrival at 0 given an emission label at 1279,
and $F_1$ for the opposite direction. For positive affine maps
with positive slopes set $P_0=F_1^{-1}$ and $P_1=F_0^{-1}$.
In the first observer's inertial frame place the other clock
along a fixed bearing at

$$
 t(i)=(F_0(i)+P_0(i))/2,\qquad r(i)=(F_0(i)-P_0(i))/2 .
$$

Both are affine, $r$ stays positive over the recorded interval,
and the proper time per step is the positive constant
$\sqrt{F_0'/F_1'}$. The two directions are thus views of a
single collinear motion. Two choices from the known readings are

| Start | $F_0(i)$ | $F_1(i)$ | Required $h$ for these maps |
|---|---|---|---:|
| 1503001 | $i+19/2$ | $(207i+1601)/205$ | 401/205 |
| 1513001 | $i+10$ | $i+19/2$ | 3/2 |

The first sloped line comes from the chord through the bounding
future readings at labels 15 and 220, raised by their lower bound
on $h$. For a unit slope in a given direction combine $f-i$ there
and $i-p$ in the opposite direction. If their extrema are $l,u$,
the midpoint offset $(l+u-1)/2$ minimizes the maximum violation
in that direction. The code checks every bounded $P,F$ interval
in both directions by exact rational arithmetic. Any positive
increase of the stated upper tolerance also satisfies the strict
endpoints. With strict endpoints the first value is an infimum.

These fits use the full archives. They do not supply a predictive
time-error model. The [relay construction](RADAR.md) instead asks
how much **one-sided** delay can account for exact recorded labels.
Neither test determines an actual physical range or the dimension
of a joint geometry. A separate timed response with known waiting
and a verified path is needed to choose between timing models.
