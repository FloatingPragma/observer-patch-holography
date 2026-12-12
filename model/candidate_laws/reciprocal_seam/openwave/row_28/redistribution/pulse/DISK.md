# Two circles can set the scale and determine Λ

**A circumference ratio can test the area identification. Two
absolute circumferences can also set the area unit.** On the specified
vacuum branch neither comparison requires access to a horizon. A trial
with a phase sum on each of three Level 202 rims fails the test.

[Transfers](disk.json) · [Calculation](disk.py) · [Scalar proof](Disk.lean)
· [Signal spread](README.md) · [Checks](test_pulse.py)

## Which two measurements?

Take two geodesic disks of unequal weights a and b, with 0 < a < b,
in a totally geodesic plane of a time-symmetric constant-curvature
vacuum slice. The centres need not agree. Keep the same sectional
curvature k = Λ/3 and the [same stress reference](../../volume_readout/VACUUM.md).
On a regular round static vacuum slice a radial plane through the
centre is an example. Assume each disk lies within its geodesic polar
chart. Survey the circumferences in proper spatial length. One option
is to sum the short tangential light times measured by supported
local observers in their calibrated proper units, in the limit of
short arcs with both directions checked. A finite survey needs an
error bound on this limit.

Suppose the disks have proper areas Ua and Ub with a common unknown
positive U. Only the ratio must be established for the curvature
measurement. A clock calibrated only at the centre will generally give
optical lengths, which require a separate lapse conversion.

For a geodesic disk let A be its area and L its circumference.
In polar coordinates the perpendicular separation per unit angle
satisfies j″ = −k j with j(0) = 0 and j′(0) = 1. Thus dA/dρ = L,
L = 2πj and L′ = 2π−kA. Integrating d(L²)/dA gives

    L² = 4π A − k A²,      X(a) = L²/a = g − t a,
    g = 4π U,              t = k U².

From x = X(a) and y = X(b) infer

    g = (b x − a y)/(b−a),   t = (x−y)/(b−a),
    U = g/(4π),              Λ = 48π² t/g².

A positive gain common to the lengths cancels from t/g. In the
[flux comparison](README.md), the complete-chart prediction for weight a
is J(a) = a(1−a/W). The delay experiment recovers the weights on
Level 2. The ten-report test on Level 202 rejects this response. Hence L²/J(a) equal on two distinct disks
forces **Wt = g**, or **Λ UW = 12π**. This is a test of the same
area formula using an interior reading. The scale still requires
proper lengths or a separately established proper U. When W is
the Level 202 weight N/2, U/2 is the inferred area per owner.
One disk alone leaves g and t confounded. A third checks the relation.

## Extending the test beyond a round reference

Even on a general smooth spatial slice a geodesic disk in an
exponentiated tangent two-plane has intrinsic curvature equal to the
ambient sectional curvature K at its centre. In normal coordinates
its second fundamental form vanishes there. Along each radial ray
of this disk the same separation equation uses its variable intrinsic
curvature. Integrating around the azimuth gives L′ = 2π−∫ K_disk dA.
Thus if the intrinsic curvature differs from the central value by at
most ε on the whole disk,

    |L² − 4π A + K A²| ≤ ε A².

Two nested disks in that plane therefore recover K with a controlled
error. Include ±ε U²a and ±ε U²b in the two X readings before
inverting, or use the unscaled inequality with bounds on U. For a
common centre and three mutually orthogonal tangent planes, the sum
of the three central sectional curvatures is half the spatial scalar
curvature. On the [time-symmetric Einstein vacuum constraint](../README.md#where-a-round-spatial-geometry-would-enter)
it equals Λ. This version needs neither a horizon chart nor a
uniform sectional curvature. The records below do not establish
three such planes.

## Check on the actual Level 202 circuit assignments

Observer 0 and the participating rim owners use the two surveys on the
[shared aperture](../../light_area/collective/README.md). The receipt
contains both manifest digests and the port digest. For each of
1, 5 and 9 use a separate charge transfer on one boundary seam.
At an untouched seam with only one common face, the first signed
response divided by the transfer gives 1/(9a) in magnitude. This
returns the weights 1, 5 and 2. The value is read before checking
the independent corner counts.

On each boundary edge use a fresh balanced one-colour transfer.
Compare a move immediately before a free step with the move just
after, then recombine the arms on the [phase instrument](../../action_area/README.md).
The visibility bound is positive on every edge. The phase is
−1/108 in the supplied action convention. Test a length proportional
to the sum of these phase magnitudes around the verified simple cycle.
The unit used below is 1/108 radian. This is a proposed spatial
calibration of the measured actions. A perimeter assembled by counting
identical links makes the same prediction.

| Face | Weight | Phase sum in units of one link | Squared sum per weight |
|---|---:|---:|---:|
| 1 | 1 | 6 | 36 |
| 5 | 5 | 18 | 64.8 |
| 9 | 2 | 10 | 50 |

The first pair increases where nonnegative curvature requires a
nonincreasing reading. Even allowing either sign of k gives g = 28.8
and t = −7.2 in these units. The third prediction is 43.2 against
50. At weights 1, 2 and 5 the second X must equal three quarters
of the first plus one quarter of the last. The exact minimum uniform
error needed to allow a line is 3.4 per X. Raise the two outside
values by 3.4 and lower the middle one by 3.4 for equality. For a
positive control, readings 39 and 35 predict 38 at weight 2 and
recover W = 40 for the common response law.

The failure applies to the combination of these three roles for
the loops, their phase lengths and their areas. A jagged boundary
can be longer than the geodesic circle at its enclosed area even
in flat geometry. This result supplies no evidence for negative
vacuum curvature. The OW-28 target needs an independently qualified
survey of the same physical disks, or a [separate horizon implication](../../static_cap/README.md).
