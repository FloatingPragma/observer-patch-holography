# Static separation on 38 boundaries and a fourth work prediction

The [timed comparison](../front/README.md) uses actual reply delays to group the owners instead of assuming a light time per layer. It includes a test with unknown interior mass.

**Observer 0 and neighbours can reconstruct a static field of separated
charge.** They need only two copies on each of the four boundaries
illustrated here. Three consecutive work readings admit a positive
vacuum curvature with an unknown starting distance. They predict
2507/75 for the fourth reciprocal work in the same units. The recorded
value is 29. Even allowing 3% per reading, the last three fail.

[Protocol and selection](DESIGN.md) · [Bookings and readings](record.json) ·
[Reader](read.py) · [Independent checks](test_layers.py) · [Algebra](Layers.lean)

## One stationary comparison

Use the [two Level 202 surveys](../../README.md) of release
`20261203-electric-seams-v1`. The receipt records both manifest
SHA-256 values and the port digest. Observer 0 is 1597151118. A label i
counts the shortest chain of mutually enrolled contacts from this
observer. Each station can compare this label with its neighbours.
The first station with an uninspected enabled exit is at 39.
All crossings from i to i+1 are known for i = 1 through 38.
These are commissioned follow-ups to the survey.

Split each cut into the smallest number of groups with no shared
endpoint within a group. It takes at least the maximum crossing degree.
That many suffice on this bipartite graph. Inserting an edge with no
common free group, exchange two alternating groups in the component
of one endpoint. The other endpoint cannot be in that component.
A connecting alternating path would have even length while the
endpoints lie on opposite sides. The [algorithm](read.py) keeps
the labels and groups in a reproducible order.

On a separate preparation per group put a positive colour at each
outer endpoint and a neutral upper single on the inside. Balance
charges on unused stations and prepare the tree flux with these
divergences. Keep all other operations parked. Record both ends of
every full exchange and compare against idle copies. In charge thirds
the electric increment looking outward from the inside is +1.
The inner endpoint gains one third. Check every charge before and
after. Subtract the measured linear term 2E₀·ΔE from the change in
squared field. In the registered action convention divide by 2κ,
κ = 18. Matched incoming fields and zero initial magnetic difference
are required. The result is the work of the field difference.

Sum the signed increments over the groups **before** reading off
a stationary field. For the set B of sites through layer i, the result
on any oriented link is

    d(u,v) = 1_B(u) − 1_B(v).

The sum on every closed walk vanishes, even if that walk leaves the
survey. All the outward crossings are known. The [free step](../../../../../SPEC.md)
therefore preserves d with zero magnetic difference indefinitely,
at fixed enrollment with no further current. The step is linear,
so the same sum can be made on each later record. The component
launches can radiate. Independent replay advances them separately
and checks both later sums. A single owner cannot change its charge
by two thirds using these labels. The two-copy sum is a comparison
across trials. For direct single-copy examples see [the three-link
cuts](../cuts/README.md).

For m crossings the sum moves Q = m thirds. The inputs have disjoint
support at launch. Their measured quadratic works add to m/(2κ).
This is the minimum for that total charge. Any field carrying Q
across the cut has sum of squares at least Q²/m there by Cauchy,
with nonnegative cost on all other links. Thus reciprocal work
per squared charge, divided by 2κ, is m. The test uses that
quantity as the candidate spherical reading. It requires linear
Maxwell scaling across charges, common units and equally spaced
prompt light times per layer. None of those physical identifications
follows from enrollment.

## Predicting the fourth work without an absolute calibration

On the static round vacuum branch write K = √(Λ/3), with central
time in light units. At prompt radial range t from the centre,
the areal radius is tanh(Kt)/K. By the [Maxwell work integral](../README.md),
work per squared charge from t to t+T is proportional to

    K [coth(Kt)−coth(K(t+T))].

For four adjacent intervals of common T, put y = Kt > 0 and
h = KT > 0. The reciprocal readings must have the form

    mᵢ = s sinh(y+ih) sinh(y+(i+1)h),    s > 0.

Use a,b,c,d for four consecutive values. Adding hyperbolic sines at
opposite offsets gives the [identity](Layers.lean)

    z = (a+b)(b+c)/(4b²) = cosh² h = (b+c)(c+d)/(4c²).

Hence z > 1 and b/a = cosh(2h) + coth(y) sinh(2h) > exp(2h).
For b > a the last test is b/a+a/b > 4z−2. Conversely these tests
determine h, finite y and a positive s, and recover c by the first
identity. They predict d = 4zc²/(b+c) − c. This removes both the
unknown common gain and the central offset. The flat limit has z = 1.
An exponential sequence can pass the z comparison yet put the
starting shell infinitely far from the centre.

| Inner layer | Two groups | Reciprocal reading |
|---|---|---:|
| 4 | 5 + 4 | 9 |
| 5 | 9 + 6 | 15 |
| 6 | 15 + 8 | 23 |
| 7 | 19 + 10 | 29 |

The first three give z = 76/75, h = 0.11521498 and y/h = 3.30352.
Their apparent ΛT² = 0.03982348 fails the fourth comparison.
The last three give z = 494/529. Even increasing both outer
values by 3% and decreasing the middle by 3% gives z < 1.
The [Lean inequalities](Layers.lean) cover all smaller independent
changes. Omitting or doubling a single contribution on the layer
4 cut gives a first change on that link of +1/9 or −1/9 in sorted
address order, against zero for the complete comparison.

The 38 cuts require 2,661 exchanges in 82 groups. Of 35 consecutive
four-interval tests, 21 have z ≤ 1 at the first triple, 13 fail the
finite positive starting condition and only the displayed triple
passes both. The fourth value was known during selection. This
is an exact consistency check. It excludes this reading of these
cuts on the stated branch. Their actual prompt times, support as
round shells and physical conversion are open. It gives no estimate
of the physical Λ.

## Replay

From the research repository root run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/record_ball/capacitor/layers
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.capacitor.layers.read | diff - "$d/record.json"
python3 -B -m pytest -q -W error -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Layers.lean")
~~~

Add `--mounted` with the [observations path](../../../../../RUNS.md#local-data-and-collider)
to the reader to verify both surveys.
