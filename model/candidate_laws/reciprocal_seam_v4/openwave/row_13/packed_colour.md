# Can the six colours separate into independent sets when both gaps widen?

**At the first idle stop with two vacancies in both gaps, a terminal colour test
excludes every mixture of independent divisions of the six positives.** Even at
the least electric price for the specified layout and charges, more than 75% of
the accepted ensemble requires all six colours in every decomposition. The
reading uses fresh copies without an earlier record of the opening.

[Predictions](packed_colour.json) · [Free evolution](packed_colour.py) · [Checks](test_packed_colour.py)

## 2a · What the holders compare

Keep the [wider guide](wider_gaps.md) and [both original low lines](release_gap.md)
of N or P, including every mixture and coherent sum. These simulated follow-ups
use Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
Park 1557807087 and the faces. Keep the fixed exterior, all seven visits
including waits, and start the nine on 446…455 before A. The
[shorter packed release](packed_release.md) uses another contact order.

At E26 on each continuing history, locate the occupied triples on
443–445, 448–450 and 453–455. The receipt names the nine holders.
Require both outermost stocks positive, two positives in each triple and
charges in thirds (−1,2,−1) N or (2,2,−1) P. Let B count this outcome.
A stricter version also requires the [idle price](wider_gaps.md) of 16 N
or 7 P above the same fixed prefix. On separate copies J also requires
three even signs on the ordered positive pairs. All rates below count
every original attempt, with failures scoring zero.

| Lower bounds per million | B | J |
|---|---:|---:|
| N | 1.46 | 1.34 |
| P | 2.35 | 2.21 |
| N at minimum price | .084 | .016 |
| P at minimum price | .145 | .099 |

Dropping earlier records changes interference. These are terminal correlations.
The [continuity argument](wider_gaps.md) through fourteen visits requires its
intermediate records. No individual history of those contacts is inferred here.

## A sharper control using only local colour answers

On B number the positives 1…6 in order. Supply the [same random ray](../row_26/pair_triple.md#local-terminal-measurements)
to all six, independently of the preparation. Each records a single yes or no.
Write q for joint rates of B and yes on the indicated ranks. Form

    K = 4 B − 4 Σ q(ij) − 10 q(123),    i < j, j ≥ 4.

**Any mixture of colour products across any nonempty bipartition gives
K ≤ 8B/9.** The division can interleave groups and depend on the layout.
To prove this, condition on a layout. The [ray moments](../row_26/pair_triple.md)
give K per hit as 10 times the mean odd probability over all fifteen pairs
minus 5 minus the first triple's alternating probability. By the
[all-word swap bound](tagged_open.md#2a--can-the-groups-now-be-independent)
this operator is bounded above by the singlet projector less D, the projector
onto determinants on 123 and 456. Indeed the first alternating projector contains D.

For any normalized singlet orthogonal to D, the marginal on the smaller side
of a division commutes with every common SU(3) rotation. An eigenvalue above
1/2 would have a one-dimensional eigenspace, hence an invariant vector since
SU(3) has no nontrivial characters. On one or two positives this is impossible
by the centre phase. On three it requires the determinant, and the other
three must also be alternating in this component. Its squared weight is at
most 8/9 because [every such product](collective.md) has squared overlap at
least 1/9 with D. This bounds every squared Schmidt coefficient, hence the
overlap of any product with its own normalized projection into the indicated
space. Two determinants on a different partition attain 8/9.

K ≤ B in general, so at least 9K−8B per attempt must be genuinely six-party.
On the ideal singlet release K=B−D in joint frequencies. The calculation
bounds B/4−9D above zero in all four rows. This certifies the colours **before**
a joint sign test. Shared entanglement can survive without a binding force.
Neither the terminal price nor the witness measures the cost of permanent
dissociation, orders isolated masses or extends [OW-04](../row_04/SCOPE.md).

## Reproduction and resolution

Enumerate every stay and move of the occupancy pattern. At every stop through
23 no layout has both gaps at least two. At 24 there are 41 possible layouts.
Intersect the forward support with the backwards cone of the requested E26
layout. Every discarded amplitude has zero final overlap. Retain all stock
orders, five singlet components, electric phases and registered exchanges
inside the cone. The [integer control](test_packed_colour.py) checks the
terminal score on every matrix element of a spanning family of singlets.

Use the [four probes](release_gap.md) at scale 10¹⁵. Allow 10⁻¹¹ numerical
error per probability and four times this per reconstructed operator.
For the actual local detector, use a lower confidence bound for 9K−8B.
An absolute error ε on each joint rate costs at most 550ε in that bound.
No physical sample resolving these small rates is claimed.

Run from the repository root with one BLAS thread.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -m "$m.packed_colour"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_packed_colour"
~~~
