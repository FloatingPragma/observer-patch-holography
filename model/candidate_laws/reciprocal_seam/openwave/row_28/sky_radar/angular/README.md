# Does 0.008538 fit the clock counts?

**The sharper 99% comparison excludes it.** On the Level 202 double-pulse
hand, the first, third and seventh tags exclude every rate from **0.007115
per reference radian** upwards, even if the reflector moves sideways. A
stationary flat path still fits all seven tags. Requiring comoving motion
lowers the exclusion threshold to **0.000220195** on that same clock. The
[earlier example](../WITNESS.md) at 0.008538 remains a valid construction
inside the *wider* timing boxes. It needed nearly all the old error allowance.
The difference comes from bounding the angle actually read by the observer.

[Retrospective design](DESIGN.md) · [Raw counts](../../comoving_echo/results.json) ·
[Interval check](check.py) · [Results and source hashes](readings.json) ·
[Independent numerical checks](test_check.py)

## What the observer can compare

Observer 0 tags the same preselected neighbour through gateway zero. The
[passive comparison](../../comoving_echo/README.md) registers a reply on
a productive exchange. It does not establish free motion or prompt light
travel. To test that interpretation, assume geodesic home and reflector,
immediate reflection, direct null legs, constant nonnegative spacetime
curvature and a stable proper-time conversion of the home hand. Each
panel uses its own readings. Divide the unwrapped phase by the number
of pulses per appointment to express it in single-duty reference radians.
The statistics cover count error under the stated calibration, leaving
those physical premises separate.

| Panel | Earlier boxes | No independence between axes required | Independent axes |
|---|---:|---:|---:|
| Level 13, single | 0.011372 | 0.010966 | 0.009395 |
| Level 13, double | 0.007981 | 0.007694 | 0.006580 |
| Level 202, single | 0.011146 | 0.010731 | 0.009121 |
| Level 202, double | 0.008539 | 0.008258 | **0.007115** |

Each entry is the first excluded grid rate from the strongest triple
in that calculation. A surviving triple test does not prove a path exists.
Each uncertainty method gives its own simultaneous coverage over the
panels. The methods reuse the same counts. There is no independent
confirmation or posterior probability for a rate.

## Direct angular error

The [detector](../../../../clocks/audit.py#L24-L37) and
[count generator](../../beacon_observation/measure.py#L53-L59) use
\(N=8{,}388{,}608\) trials per axis. For cosine and sine counts \(C,S\)
take the argument of
\(Z=(C/N-1/6,S/N-1/6)\). For true direction
\(u=(\cos\theta,\sin\theta)\), the mean is \(Ru\) with
\(R=1/\sqrt{48}\). Allow each click probability to differ from its
calibration by at most \(\epsilon=10^{-10}\). Keep the original
assumption that true advances lie between zero and \(\pi\) with no
missed turns. The code checks the measured advance margins.

For \(0<\delta<\pi/2\) an angular error at least \(\delta\) requires
\(v\cdot Z\ge0\) for one of the two unit normals
\(v=\pm\cos\delta\,u_\perp-\sin\delta\,u\). The mean of each projection
is at most \(-x\) with
\(x=R\sin\delta-\sqrt2\epsilon\).
For independent trials across and within the two quadratures, the squared
ranges of its summands sum to
\((v_1^2+v_2^2)/N=1/N\). Hoeffding and a union bound over both directions
for all 390 angles give
\[
 \Pr(\text{any angular error}\ge\delta)\le780\exp(-2Nx^2).
\]
At **0.005677** raw radian the upper bound is 0.009999715708.
Independence between timestamps is unnecessary. The count includes
the two remote panels even though only the four home panels set the limits.

**Control allowing dependence between quadratures.** Retain independent
trials within each bank. An angular failure requires a deviation from
the mean of at least \(y=x/\sqrt2\) on one axis. The range of the
calibrated probabilities bounds each Bernoulli variance by 0.215.
Bernstein's inequality and both tails of all 780 frequencies give
\(1560\exp[-Ny^2/(2(0.215+y/3))]\). At **0.007700** raw radian
the upper bound is 0.009268633065. Even this more conservative
calculation excludes 0.008538 on the double-pulse Level 202 hand.

## From counts to the upper limits

For launch and receipt \(s,r\), use midpoint \((r+s)/2\) and half-time
\((r-s)/2\). For three midpoints with gaps \(a,b\) and half-times
\(X,Y,Z\), the [free-path argument](../README.md#what-the-receiver-needs)
and [finite identities](../Echo.lean) require
\[
 \frac{\sinh(hb)\sinh(hX)+\sinh(ha)\sinh(hZ)}
 {\sinh(h(a+b))\sinh(hY)}\ge1 .
\]
The most favourable timestamps extend both outside half-times and
shorten the middle one by the raw allowance divided by duty. This
corner also covers changes of midpoint because the interpolated
range changes slower than the midpoint, as in the
[endpoint proof](../README.md#seven-actual-tags-on-the-registered-apertures).
For each numerator pair the denominator pair has a larger maximum
and a larger sum. The logarithmic derivative of \(\sinh(ht)\) in
\(h\) is increasing and convex in \(t>0\), so both terms decrease.
This checks the entire upper tail.

The replay uses 40-digit interval arithmetic on integer-centred click
counts. It checks all 35 triples per panel, the strict ratio on both
sides of every grid boundary and the monotonicity conditions. For tags
1, 3, 7 at 0.007115 on the double-duty Level 202 hand, the ratio is
at most **0.999998569402**. The 14 distinct timestamps permit a common
duration of **1.448** at unchanged midpoints, a flat stationary control.

For the earlier example alone use tags 1, 4, 7. At 0.008538 even a raw
error allowance of 0.008272 gives an upper ratio of 0.999999138271.
A fit requires at least one larger angular error. Under the independent
sampling model the simultaneous tail bound at that tolerance is below
\(3.21\times10^{-8}\). This is a bound on clock errors under the model.
The analysis and choice of example are retrospective.

## If the beacon follows the expansion

On the [comoving vacuum branch](../../comoving_echo/README.md) a fixed
comoving distance requires the same integral of \(e^{-ht}\) from launch
to receipt on each tag. For earlier and later midpoints \(a,b\), half-times
\(X,Y\) and reference time allowance \(d=0.005677/2\), the largest possible
late-to-early integral ratio is
\[
 e^{-h(b-a)}\frac{\sinh(h(Y+d))}{\sinh(h(X-d))}.
\]
This extends the later interval and shrinks the earlier one. The ratio
decreases with rate because its log derivative is the earlier weighted
mean time minus the later one, strictly negative on disjoint intervals.
Among all 21 Level 202 double-duty pairs the first and seventh exclude
**0.000220195 per reference radian and above**. The ratio there is
below 0.999999967. This is a different physical hypothesis from a free
oblique reflector and uses the same simultaneous angular allowance.

## What would connect this to the proposed vacuum term?

Let \(T\) be independently calibrated proper seconds per reference
radian. The vacuum interpretation would give
\(h=cT\sqrt{\Lambda/3}\). With the
[conditional screen forecast](../../static_cap/README.md) of
\(1.7910961\times10^{-18}\ {\rm s}^{-1}\), the new bound would
require \(T\) below about **125.88 million Julian years per radian**.
Setting 0.008538 equal to that forecast would require about 151.05
million. Assigning one Planck time per pulse instead predicts
\(1.33448\times10^{-61}\) per reference radian, far below this
instrument's resolution. The [unit calculation](../units.py) and
[calibration counterexample](../../../../clocks/UNITS.md) separate
those assignments. No physical seconds scale or horizon identification
comes from these tags.

On the comoving interpretation the calibrated prediction would require
less than **3.896 million Julian years per reference radian**. A check
without any conversion to seconds compares the first and last launch.
The [same calculation](../units.py) uses both endpoint errors to give
less than 0.833% possible scale growth against more than 37.87% required
by 0.008538. If a pulse were one Planck time, growth from the proposed
vacuum term alone would be below 5.023 × 10⁻⁶⁰ over this span. That
calibration passes this test along with zero growth.

## Replay

From the research root with Python and mpmath, use the archived receipt
of release `20261203-electric-seams-v1`. [The output](readings.json)
pins its SHA-256, both aperture manifests, beacon identities and tags.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.sky_radar.angular
python3 -B -m "$m.check" --verify
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.sky_radar.units
python3 -B -m unittest "$m.test_check"
~~~
