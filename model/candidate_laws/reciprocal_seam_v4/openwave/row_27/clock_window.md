# Can two receivers weigh a source from their common history?

**Observer 0 and B agree on 152,773,438 other home reports. Two reports set the sharp limits on a proposed common clock comparison.** With a stationary optical interpretation, B's duration in central time per entry lies strictly between 10223/10236 and 6512/6509 central intervals. Both a flat reading and a positive mass reading fit this comparison. The difference is observable in principle with independent clocks and a source-centred survey.

[Joint count and two witnesses](clock_window.json) · [Streaming reader](clock_window.py) · [Independent arrival and travel-time tests](test_clock_window.py) · [Seven histories](../slice202/ranges.md) · [Spacetime implications](exterior.md)

## Match the reports before reconstructing a geometry

Use the Level 202 radius 13,952 primary, seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. C is observer 0, offset 1597151118. B is 1565594273. The home event at each receiver sets only its own zero. Each received the other's initial report at count D = 3728.

Intersect their two certified journals by origin, checking the initial loads agree. Exclude only the two homes. For each of 10,238 B counts keep the earliest and latest C arrivals. No other C count in that bin can tighten the test below. The two decisive rows are

| Origin | Initial load | C arrival a | B arrival b | Ingress slots C, B |
|---|---:|---:|---:|---|
| 1904607654 | 0 | 13952 | 10236 | 0, 0 |
| 1545289782 | 1 | 6512 | 10238 | 0, 0 |

The measured facts end at the journal comparisons. A first arrival is a report about a home reading, with no later position of that origin measured. The Level 202 display groups up to 32 entries together. Use the actual counts.

## A comparison without a common origin of time

Test stationary receivers, direct earliest signals with reciprocal optical travel times, constant entry intervals in one static time coordinate and no extra relay waits except rounding to the next entry. Use C intervals as units. The C and B times of entry j are j and β+αj. Travel time L between them satisfies L+β ≤ D and L−β ≤ αD by the reciprocal home receipts. For the same flash let X and Y be the two arrival times before rounding. Then

    a−1 < X ≤ a,     β+α(b−1) < Y ≤ β+αb,     |X−Y| ≤ L.

The last inequality is the optical triangle inequality. Eliminating the epoch and distance gives

    a−1−D < α b,       α (b−1−D) < a.

The first row maximizes the lower bound, the second minimizes the upper. Equality fails at the corresponding receiver's open bin edge. A delay between exposure and forwarding, moving stations or a different tick calibration changes the test.

For this comparison alone the bounds are sharp. Take L = (1+α)D/2, β = D−L. Both home arrivals are on time. Each pair of bins then permits |X−Y| < L. Place the event at optical range (L+X−Y)/2 along a shortest path, emitted at (X+Y−L)/2. Both receivers see the specified flash. The construction uses separate emission events and free epochs. It need not preserve the full order among the origins, later consultation records, ingress bearings or membership of the home events in a common antichain. [Using later dependencies](threshold_clock.md) is a genuinely stronger comparison.

## A conditional gravitational measurement

Suppose C and B are held at radii R and 2R on one radial line outside the same static spherical body. Adopt the [exact exterior hypotheses](exterior.md) with zero cosmological term. Let q be B's proper time per entry relative to C's, calibrated separately. For gravitational length μ = G_N M in c = 1 units set h = 2μ/R. Then

    z = q/α,     z² = (1−h/2)/(1−h),      h = 2(q²−α²)/(2q²−α²).

When q = 1 and the mass is nonnegative, the first arrivals give 0 ≤ h < 531934/105041663 ≈ .00506403. This uses no source-dependent field readings. For one compatible scale integrate the radial travel time in central proper units,

    L = √(1−h) R [1 + h ln((2−h)/(1−h))].

The two examples in the receipt have μ = 0 and μ ≈ 4.716 in central tick lengths. Each has the same pair of home counts and admits every shared arrival bin. If an independent test also identifies the entire two-way dependency threshold with exact static accessibility, positive mass under q = 1 requires α > 10224/10225. This sharpens the necessary upper bound to h < 20449/52285537 ≈ .000391103. Since L ≤ D and the logarithmic contribution is positive, μ < .730 central tick lengths. This last comparison uses the two receivers. The positive example for the weaker test fails it.

With q free, any h in [0,1) is compatible with α = 1 by choosing q = z. These histories give no independent q, stationary source, central radius, transparent vacuum annulus or value of G_N. A radial ray also cannot stand in for the [held oblique comparison](exterior.md#why-a-local-bearing-alone-misses-part-of-the-effect). No catalogue mass or bending detection follows. The bound is on what one specified reconstruction could assign, conditional on the clock and geometry premises. A test of attraction must predict the clock and acceleration from a separate source measurement.

## Replay

From RER run the command below with `observations` containing `journals` and `level202-r13952`. It verifies the manifest, panel and packed and decoded journals. The receipt stores the SHA-256 of the two extrema per B count as consecutive little-endian signed 64-bit integers, minimum then maximum, starting at one. Without the flag only the two deposited extremal witnesses and their implications are replayed.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$p.clock_window" --observations "$observations"
.venv/bin/python -B -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_clock_window"
~~~
