# Could the seven echoes start with a nearby release?

**Only with a long unobserved history on this interpretation.** If the same reflector started beside observer 0 at relative rest and then fell freely while the observer held station, it had to be released **over 9,055 reference radians before the first home record**. The recorded hand spans about 46.31 radians. Even allowing that history, both flat space and a positive vacuum rate admit all seven measured time pairs. The comparison uses the [supported station geometry](../support_echo/README.md) and the [sharper clock intervals](../sky_radar/angular/README.md). This retrospective test uses the same data and uncertainty budget.

[Bounds](readings.json) · [Interval replay](measure.py) · [Numerical cross-check](test_age.py)

## What is recorded

Use the preselected gateway zero at Level 202, radius 3,000, release `20261203-electric-seams-v1`, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. Observer 0 times seven passive exchanges with its registered neighbour. The [counter receipt](../comoving_echo/results.json) gives the absolute identifiers. The double-pulse angle divided by two measures reference radians. The simultaneous error allowance on each timestamp is 0.005677/2 at 99% coverage under the independent counter model, calibrated quadratures and resolved winding. The first home reading is the observer's local origin. No clock before that reading was recorded.

For the test assume an initially coincident release at rest, outward radial motion, prompt direct null legs, a supported static receiver and stable conversion to proper time. This is an additional proposed preparation. The passive detector records no launch of a free mass. Neither a prior history nor a particular scale in seconds is assumed in judging the actual observations.

## Eliminate the unknown release time

Write a,b for send and return, measured from the common release. Put s = r/R for a static station in a pure vacuum patch of horizon radius R, K for its local redshifted rate per hand radian. Then the vacuum rate in the same units is K√(1−s²). The flat uniformly accelerated case has s = 1, K positive. The [echo equation](../support_echo/README.md) is

    s = 1/(exp(Ka)−1) − 1/(exp(Kb)−1)
      = (K/4) ∫ₐᵇ csch²(Kt/2) dt.

Every tag must give the same integral. On positive times the weight falls faster than either 1/t² or exp(−Kt). Indeed sinh(z)/z increases strictly, and exp(Kt) csch²(Kt/2) = 4/(1−exp(−Kt))² decreases strictly. For either comparison weight the late integral divided by the early one must therefore exceed one on disjoint tags. This follows by bounding the quotient of weights above on the later interval and below on the earlier interval. Allowing the earliest possible late send, latest late return and the reverse on the early tag maximizes the ratio.

For the inverse square, put the origin at the earliest allowed send of tag one and write T for time since release at this origin. With adjusted endpoints a,b and c,d relative to it, the upper ratio is

    (d−c)/(b−a) × (T+a)/(T+c) × (T+b)/(T+d).

Both factors increase with T wherever the shortened early interval follows release. This includes any admissible release just inside the first send interval. At T = 9063, tags one and seven give at most **0.999999664179**. Hence T > 9063. The first possible send lies less than eight radians after the earliest possible home reading. This gives the stated conservative bound. Since K s is below the first duration divided by the product of its endpoint ages, the support acceleration divided by c in hand units is less than 1.770 × 10⁻⁸ per reference radian.

For the exponential weight the unknown time offset cancels. The [comoving integral bound](../sky_radar/angular/README.md#if-the-beacon-follows-the-expansion) then applies as a necessary inequality. At K = 0.000220195 even the largest ratio is below 0.999999967 for tags one and seven. The ratio decreases thereafter. This excludes K at and above that value under this release model as well. No lower bound on vacuum expansion follows.

## Two preparations the recorded times do not separate

For controls only, place a hypothetical release 20,000 radians before phase zero. Fix a trial interval of 1.448 centred 26 radians after phase zero. For flat acceleration solve the echo equation there with s = 1, giving K near 3.6106063 × 10⁻⁹. In a second construction set K = 0.00005 and use the same trial interval to determine s near 0.00006647. The second vacuum rate exceeds 0.00004999999988 per reference radian. These are constructed alternatives, with no claim of estimating a cosmological number.

At each of the seven measured midpoints, extend or shorten the half-duration. The echo expression increases continuously. Interval arithmetic brackets a solution strictly inside every box in both constructions, with at least 0.0001 radian to spare at each endpoint. The 14 endpoints are distinct and the winding margins preserve their order. These are timing controls only. A recorded release at observer 0's own home origin would reject both histories outright. A separately prepared release and two disjoint timed echoes could instead estimate the curvature, with another echo to check it. The [static horizon test](../static_cap/README.md) is a separate route.

From the research repository root run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.release_age
d=model/candidate_laws/reciprocal_seam/openwave/row_28/release_age
python3 -B -m "$m.measure" | diff - "$d/readings.json"
python3 -B -m unittest "$m.test_age"
~~~

For a mounted archive add `--manifest` and the path to the Level 202 radius 3,000 manifest to the measurement command. The standalone replay verifies the sealed clock receipt and its manifest reference.
