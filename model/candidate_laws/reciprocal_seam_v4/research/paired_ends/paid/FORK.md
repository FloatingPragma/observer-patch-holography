# Does the first return measure a distance between stations?

**2a · Changing only P's live port changes H's first
return from four counts to two.** The faster setting
places P between H and R if the inferred times are
shortest lengths. H can distinguish the two returns
by direction in its electric response. Treating those
directions as undistorted bearings on a unique shortest
ray fails on the same records.

[Return simulation](fork.py) · [Independent free paths](test_fork.py) ·
[Disjoint apertures](../../../openwave/row_27/aperture_clock.md) ·
[Turn calibration](../../../openwave/row_27/aperture_delay.md) ·
[Colour survey](STATIONS.md)

## Which apparatus changes?

Use release `20261203-electric-seams-v1`, Level 202,
run `level202-r3000`, seed 2026120202, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
The [fork](../../../openwave/row_27/fork_light.json) and
[additional records](../../../openwave/row_27/aperture_clock.json)
have SHA-256 after LF normalization, respectively,

    49bedf60169f18865db25bdab17ecd06cf64db040fa2f2fb92fcfb32adc1c23c
    7aabcc0ec116a44b31d847f0293fe277c86e2a80c0d08ec2f7eb06bb1a4303af.

These are calculated follow-ups. The archive supplies
the registration. H (1549354375) uses port 8 and
analyses with 8 and 2. P (1549354416) selects 8, 0
or 2 for an entire comparison. R (1549365868) uses
10. Hold matter fixed. Each sender counts continuing
records after launch, waits included, with one supplied
field step per count. No alignment of time origins
is needed.

On separate copies apply opposite flux displacements
and divide the response difference by the displacement
difference. The unit impulse calculates this exactly by
linearity. Each mirror applies a flux kick ±vvᵀq or
stays idle, with v its signed incidence and q the
potential. These supplied mirrors can do work. Keep
each sign fixed through all seven readings. For one
mirror take the half difference and the half sum less
idle. For two mirrors take the mean weighted by the
product of their signs. Retain all trials.

## What changes at H?

| Port at P | Odd onsets HP, HR, PR | Even onsets | Mixed at any station | Mixed leading sign response at H8 |
| ---: | :--- | :--- | ---: | ---: |
| 8 | 4, 6, 4 | 5, 7, 5 | 7 | 1/472392 |
| 0 | 2, 6, 4 | 3, 7, 5 | 6 | −1/39366 |
| 2 | 2, 6, 4 | 3, 7, 5 | 6 | 1/78732 |

Each single onset agrees in both directions. In the
face order of the disjoint experiment, H8 is U−C,
H2 is F−U, and P8 is X−Y. The oriented walks give
P0 = Y−C and P2 = C−X. The face C here is a field
label. The holder C of the colour survey plays no
role in the definition. P0 and P2 share C with H8.
Their first responses cancel in the sum −P8.

With diagonal inverse weights D including the factor
1/3 and incidence Laplacian L, put T = 2I−DL/3.
The first three free transfer matrices are D, TD,
(T²−I)D. Contract between launch and receiving
incidences. Their first nonzero scalar transfers are

| P port | H8 to P | H8 to R | P to R |
| ---: | ---: | ---: | ---: |
| 8 | 1/54 | −1/324 | −1/54 |
| 0 | 1/3 | −1/324 | 1/81 |
| 2 | −1/3 | −1/324 | 1/162 |

The short H to P link needs only the common face.
Links at two need only adjacency. R's two faces have
all immediate neighbours included, sufficient for
the intermediate sum on the three-count HR link.
Every first single return is the square of its
transfer. The first even return has one extra local
response at the mirror. Both mirror orders contribute
to the mixed return, giving twice the product of the
three entries. The [checks](test_fork.py) compare
these products with explicit feedback and all earlier
zeros. Absolute error at most 5 × 10⁻⁷ per normalized
contrast separates each leading scalar from zero
on these discrete clocks. These are resolution
requirements on exact calculations.

## 1 · What if the triangle has a straight angle?

Assume stationary reciprocal travel durations, fixed
sender delays, fixed mirror waits and a calibrated
one-count local self response at each mirror. Let cᵢ
be the duration of a count in common units. The even
onset exceeds the odd onset by one sender count in
every direction. At each mirror j this gives
cᵢ = cⱼ + wⱼ for both senders. Hence all rates agree
and all waits vanish. Use H units. Reciprocity of the
odd times gives a common sender delay b. For the
three distinct odd times tᵢⱼ and any mixed onset u,

    tᵢⱼ = 2dᵢⱼ + b,      u = d_HP + d_HR + d_PR + b,
    b = t_HP + t_HR + t_PR − 2u.

All three panels give b = 0. This argument allows
equality in the triangle inequality. Dropping the
local calibration restores a timing ambiguity. The
calculation uses the supplied count axis. It gives
no duration in laboratory units.

## 2b · Which physical interpretations fail?

A universal range derived from these first responses
would assign HP both one and two. The P0 and P2
responses use overlapping detector supports. Neither
establishes propagation between separated point probes.

Even at fixed P0 the inferred lengths obey HP + PR = HR.
In a geodesic space with a unique minimizing HR ray,
concatenating minimizing HP and PR paths must give
that same ray. Suppose the leading two-component
return at H is a fixed map of the initial bearing
times a scalar gain. The two columns must then be
proportional. H measures instead

    P = (1/9, 0),     R = (1/104976, −67/7558272).

Their determinant is −67/68024448. Entry errors e
cost at most e times the sum of absolute entries
plus 2e². The same 5 × 10⁻⁷ allowance preserves
the sign. A delayed proportional copy matching the
H8 single reading fails at H2. Multiple rays, distinct
polarizations or instrument-dependent transfers can
give different columns along one bearing.

On the disjoint P8 comparison, suppose in addition
that Euclidean lengths apply and the local response
metric gives ordinary angles. The law of cosines
requires squared sine 7/16 at H. The gain-independent
[echo invariant](../../../openwave/row_27/aperture_clock.md)
gives 20102/511503. This excludes that joint
identification. Interpreting H's two response
components as full spatial bearings needs a
calibration of its own.

H also participates in the colour experiment.
Shared registration alone does not turn its filter
distances into these field travel times. A test of
a common metric needs independently separated
apertures with matching event labels and a measured
relation between the two kinds of direction.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.research.paired_ends.paid
python -B -m "$p.fork"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_fork"
~~~
