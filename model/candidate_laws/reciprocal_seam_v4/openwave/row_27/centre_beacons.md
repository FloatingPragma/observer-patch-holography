# Can the centre predict a return between two other stations?

**Yes on a restricted set.** Separate beacons give the centre five directions. For four of the stations the central readings and a flat optical interpretation pick out each of six round-trip counts between them. Both directions pass. Adding the fifth station gives two contradictions if the detector angles are full angular separations. The comparison uses no sky coordinates, synchronized clock zero or cross-link fit.

[Allow elevation](elevation.md) · [Test four clocks without angles](four_clocks.md) · [Raw comparisons](centre_beacons.json) · [Replay and test](centre_beacons.py) · [Six incoming currents](front_current.md) · [Two-pulse method](echo_clocks.md)

## Separate the angular reading from the timed returns

Use Level 3, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`. These are simulated follow-ups on the enrolled chart with matter held. Use the five eligible faces of the earlier mirror survey. The centre is the instrument on face 127 read by observer 346 together with the six neighbouring seam readers. This choice of local origin does not identify a gravitational centre.

* **Direct beacons.** On independent copies, each station sends two potential impulses ±.1 on its own face 64 local counts apart with independent fair signs. No mirror acts. At the centre use the signed mean for each pulse divided by .1, averaging over the other sign. The second pulse travels over the first pulse's residual field. The central flux responses occur 64 receiver counts apart for each station.
* **Directions.** The six readers report the signed seam differences one count before their face 127 response. This relative offset can be taken on each local record. The nonzero responses are 1/9 on the listed spokes at both sends. Sum their squared readings as vectors at 60° steps around the calibrated ring, starting at face 39 towards 41. These weights follow from the [incident energy balance](front_current.md#check-by-an-energy-balance). They reproduce the earlier mirror directions without using a reflected pulse.
* **Radar.** On fresh copies use a single signed launch and the [on/off mirror](triangle_echo.md) with unit gain at the other station, always enabled in the on arm. Each sender reads the first contrast at its own launch face. The centre gets four counts to every station. Reserve the other pairs for a separate comparison.

| Owner | Face | Earlier spokes | Bearing |
|---:|---:|---|---:|
| 325 | 115 | 113 | −60° |
| 105 | 45 | 39, 113 | −30° |
| 104 | 47 | 39 | 0° |
| 84 | 40 | 39, 41 | 30° |
| 87 | 7 | 41 | 60° |

Each reading uses fresh terminal copies including misses. The [field step and record convention](../../../reciprocal_seam/SPEC.md#declared-construction) are supplied. Comparing signs removes independent backgrounds by linearity. The checks replay the full face update and independently sum the shortest paths. Across d contacts the earliest potential-to-flux coefficient is the sum of the path weight products divided by 3^(2d−1) and by every intermediate area. Each term is positive. Reciprocity gives the same reverse coefficient. The prompt mirror therefore returns the square of that coefficient at count 2d. **Evenness alone** enters the geometry prediction. An imposed wait or a cancelling launch could break it.

## A necessary condition before reading the other links

Test static Euclidean optical distances between points, the measured directions as central bearings, and unchanged constant travel time for repeated sends. A station has a stable duration per count in this comparison. Use central intervals as units. Allow each beacon emission and reception event anywhere in its single reported bin. Equality of the two underlying intervals bounds the station's conversion by 63/65 and 65/63. This argument compares elapsed intervals only. It does not identify proper time.

For radar take launch at the count boundary, no extra delay or intermediate rounding and only final reception in bin (n−1,n]. Two central round-trip durations a,b lie in (3,4]. For angular separation θ the proposed cross round trip has duration

    T² = (a−b)² + 4ab sin²(θ/2).

For half-angle h with uncertainty u=.000073, T is at least 6 sin(h−u). Its maximum is at a corner by convexity of the distance, so it is bounded by the larger of 8 sin(h+u) and √(1+48 sin²(h+u)). Intersect with ((n−1)·63/65, n·65/63] for each even n.

| Separation | Allowed counts | Observed pairs of faces and counts, both directions |
|---|---|---|
| 30° | 2 | 115–45, 45–47, 47–40, 40–7 all 2 |
| 60° | 4 | 115–47 and 45–40 give 4. **47–7 gives 2.** |
| 90° | 6 | 115–40 gives 6. **45–7 gives 4.** |
| 120° | 6 or 8 | 115–7 gives 6 |

For a joint consistency check, equal clock units and central round trips of 11/3 give all six pair bins among the first four stations. This example is chosen after inspection. The bounds above do not use that value. The split into the four and the extra station was also made after inspection. The test is retrospective, with the cross returns excluded from the angular and clock calibration.

At absolute error 10⁻⁷ per raw mean the echo error is at most 2×10⁻⁶. A threshold of 10⁻⁵ separates zero from the smallest tested first contrast, 1/59049. With the same conservative error δ per spoke, angular error is bounded by asin[81(4δ/9+6δ²)] < .000073 radians per direction. These are required resolutions. The local bearing convention is itself a hypothesis of the flat test. A nonpoint aperture, a changed flight law or a delay outside these assumptions can change the result. The mismatches do not identify curvature, a light deflection or a mass.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$p.centre_beacons"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/row_27/centre_beacons.py
~~~
