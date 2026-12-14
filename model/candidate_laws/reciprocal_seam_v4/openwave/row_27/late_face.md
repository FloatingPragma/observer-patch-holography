# The last face rules out a common travel-time scale

**A single clock at 346 distinguishes two optical descriptions.**
An angular scale can reproduce the first responses back at face 127,
but it predicts a response too early at the neighbouring face 126.
This also happens for straight chords through the same sphere.

[Echo records](triangle_echo.json) · [Pulse, mirror and controls](triangle_echo.md)
· [Sky comparison](echo_sky.md) · [Checks](test_late_face.py)

Use the same signed pulse at 127 on the Level 3 chart, with the native
spring and continuous mirror operation. Use 346's count zero at launch.
Read the individual raw flux responses on separate copies. With the
mirror on 41 the first response at 127 is 1/9 at count two. With the
mirror on 40, the first response at 126 is 2/2187 at count **five**,
one count after 127. The outward response at 40 starts at two with
coefficient 2/27. The return from 40 to 126 starts at three with
coefficient 1/81. Only their product enters the first return. Both
detections clear the earlier .00005 threshold with the stated .000002
response allowance. These comparisons use the same background on both
arms of each sign test. The [source mixtures](../row_26/flux_pair.md)
leave these response differences unchanged by linearity.

## Test a proposed reading of those bins

Treat each face as a point on the [three-mode sky](../row_26/cap_mix.md).
Let T(θ) be the common nonnegative travel time in receiver ticks for
one direct leg of angular length θ. Require T(θ)/θ nonincreasing over
the tested angles. This includes any common speed along great circles
or chords. Allow the same nonnegative extra time d on both round trips.
Suppose the first nonzero response in bin k means physical arrival in
(k−1,k] with no additional sampling en route.

| Leg | Angle, radians |
|---|---:|
| 127 to 41 | a = .22477701 |
| 127 to 40 | b = .34040306 |
| 40 to 126 | c = .49071689 |

The early bin gives 2T(a)+d ≤ 2. Since b,c > a and
λ=(b+c)/(2a) < 1.849,

    T(b)+T(c)+d ≤ 2λ T(a)+d ≤ 2λ < 3.698.

The late bin requires a value strictly above four. A separate total
delay on the late path would have to exceed that on the early path by
more than .302 ticks. The contradiction persists even allowing .01
radian per leg, since b+c+.02 < 4(a−.01). The delay margin uses the
nominal angles.

**Timing control.** At 4.42 ticks per radian along arcs, zero common
delay gives bins 2, 2 and 4 at 127 for mirrors 39, 41 and 40. The
return via 40 lands in bin four at both 128 and 126. Adding .34 ticks
at 126 alone puts this last response in bin five. This control tests
these bins only. The extra delay is supplied.

Thus the measured delay and aperture cannot both be interpreted as
point-to-point propagation on this simple sky with one common delay.
Intermediate sampling, unequal receiver delays or a different optical
survey could evade the comparison. The mode directions alone supply
neither proper radii nor a launch angle relative to a physical radial
direction. No exterior clock ratio or gravitational bend follows.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_late_face"
~~~
