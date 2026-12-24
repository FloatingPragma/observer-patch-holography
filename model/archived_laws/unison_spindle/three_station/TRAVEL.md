# Where could the three stations be?

**Home 494 gets the return within three active writes.** In a
chart centred on that sender, with unit radial light speed and
one time unit per sender write, a causal return cannot have reached
past 1.5. This transfers to a chain of causal legs with arbitrary
waiting. The number is an upper bound. No light ray has been
identified. Putting all three stations out on the proposed angular
wall instead gives a contradiction.

[Route and controls](README.md) · [Angular test](aperture.py)
· [Per-write bounds](aperture.json) · [Geometry checks](test_bounds.py)
· [Finite algebra](Transit.lean)

## 1 · Which events have to be ordered?

Start at the outgoing comparison at 494 during active write 199.
Use the arrivals at 506 and 500, and end at the incoming comparison
at 494 during 201. The [local journals](test_words.py) show the output
of one contact entering the immediately following slot of the next
holder on all eleven handoffs. The prepared settings can be available
before the arrival. The result of applying that setting to the
arriving load depends on the load.

Test the hypothesis that this dependency is carried locally in
order by causal paths in a single chart. Baseline timing uses just
the first and last writes at 494, allowing each its entire duration.
No duration is assigned by counting subslots. Locality, timing of
availability and signal support are hypotheses. A nonlocal encoding
of the records could evade this test.

## 2a · Bound the angular ruler during the transfer

Use the [original deliveries](owners.json) and separately the 24
complete control histories. Each supplies its own [real loop
readings](angles.npz) on labels 198 through 202, one extra cut
at each end. Use the same [calibrated projection](../optical_response/SKY.md)
on each label. This test allows different skies on every label.
It requires no extrapolation from a long-time fit.

The 36 independent coordinates $y$ from the dipole and quadrupole
products have conditional variance $v=97/300$ each. Consider a
degree-four-or-lower real sky $k$ with coefficient vector $c$ in
the normalized angular basis. Use the actual sampling matrix $D$.
Keep the full ellipsoid $\|Dc-y\|^2\le95v$. Under the independent
Gaussian detector its tail for a specified true mean in this model
is $3.23\times10^{-7}$ per test. The choice of route and comparison
is exploratory. No independent confirmation probability is inferred.

For least squares $\hat c$ with residual $R=\|D\hat c-y\|^2/v$
the coefficient error is at most
$\sqrt{(95-R)v}/\sigma_{\min}(D)$, with $\sigma_{\min}>24.59$.
The full basis has norm 5. Hence everywhere

$$
 k \le \hat c_0+\sum_{j=1}^4\sqrt{2j+1}\|\hat c_j\|
       +5\sqrt{(95-R)v}/\sigma_{\min}(D),
$$

where $\hat c_j$ is the degree-$j$ block. The [check](test_predictions.py)
finds a positive constant sky inside every ellipsoid. It bounds
every admitted sky above by 2.14 over all directions and all 125
cuts. For positive skies with the [proposed angular calibration](../optical_response/ANGULAR.md)
$F=R_0/\sqrt{k}$, $R_0>16.41$, this gives $F>11$ at each cut.
Require this floor throughout the three writes, as would follow by
interpolation without undershoot and the indicated alignment of
labels. Rapid intersample excursions, higher harmonics and different
calibrations remain open. Statistical tolerance is separate from
the geometric hypotheses.

## 2b · A finite-time focusing test

Use the proposed metric $-dt^2+dr^2+S(t,r,n)^2d\Omega^2$ on
$0\le r\le L$ with $L\ge3$ and $S(t,L,n)=F(t,n)$. Assume
nonnegative radial null Ricci curvature in both directions and
positive $S$ away from a regular centre. The [radial identity](../optical_response/RADAR.md)
makes $S$ concave along either affine radial ray. This is a finite
wall, so the hypotheses about infinity in the [Gao and Wald time
delay theorems](https://arxiv.org/abs/gr-qc/0007021) are unnecessary.
The bound below follows directly from the assumed metric.

Suppose a trip from wall to wall takes $0<T\le3$. A point at
time $t$ after departure has depth $x=L-r\le\min(t,T-t)$.
Use the radial ray from the wall to this point and continue it
inwards through the longer remaining time $y=\max(t,T-t)$.
Reverse the time direction of this argument if the past is longer.
Both endpoints stay in the observed slab since $x+y\le T\le L$.
By concavity, $S\ge11y/(x+y)\ge11T/(T+2x)$.
This allows a radius that varies nonmonotonically into the interior.

Let $X$ be maximum depth and $z=2X/T$. The total radial variation
is at least $2X$. The [triangle certificates](test_bounds.py) give
a lower bound $g$ on the sum of angular distances using unit chord
projections over entire spherical triangles. The launch is at 494.
For arrivals within the receiving homes $g=0.472012$ is conservative.
Allowing each arrival anywhere in the hull of both participating
homes still gives $g=0.388956$. The arrival sets are 506 or 485,
500 or 503 and 494 or 489. The widened test still requires a
continuous causal chain through the arrivals.

The triangle inequality for integrated absolute radial and angular
lengths now gives

$$
 T^2\ge (2X)^2+(11g/(1+z))^2,\qquad
 (11g)^2\le T^2(1-z^2)(1+z)^2\le 9\cdot27/16.
$$

The maximum factor is $27/16$ at $z=1/2$. Even the smaller $11g$
exceeds four. Thus these simultaneous assignments fail. On the
[original fitted interiors](../optical_response/RADAR.md) one also
has $S\ge r F_{\min}/L$ everywhere, so every leg costs at least
$F_{\min}$ times the chord gap by comparison with Euclidean
length. With $F_{\min}>18.05608$ the local total exceeds **8.5226**
and the widened total exceeds **7.0230** writes.

## A centred alternative

Place the sender at $r=0$. Radial variation alone gives
$2r_{\max}\le3$. The new [flat-core examples](../optical_response/null_convergence/CORE.md)
agree throughout this region even though their total volume changes
in opposite directions. The [particle current](CURRENT.md) tests
the additional demand that the same chart contain moving charges
and their gravitational response. The [other packet arrivals](DIRECTIONS.md)
test whether one can assign distances just by counting delivery
writes. The three-write comparison gives no measurement of the
proposed [97-write return](../optical_response/RELAY.md).
