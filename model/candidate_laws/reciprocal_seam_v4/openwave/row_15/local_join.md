# Can the observers price a join from the first sweep?

**Two releases agree on every charge, squared cut and contact sign through count three. They also agree on every conserved joined mean. Yet their isolated means differ by .07813 radians per sweep.** At count four an ordinary contact sign distinguishes the releases. A [coherent comparison with the bypass](joined_action.md) measures the missing contribution directly under one calibration.

[Detector and preparations](local_join.py) · [Frequencies](local_join.json) · [Independent propagation](test_local_join.py) · [Bridge control](resonant_bridge.md)

## What the holders compare

Use the first six holders of the [twelve-holder path](../row_13/fragment_meter.md) from 1557806156 to 1557804864. Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac` supplies the addresses and priorities. This is a new simulated preparation on archived wiring. The signed ten is a different experiment.

Use the [six-holder wiring and exterior](resonant_bridge.md#a-comparison-on-the-registered-clock). In order along the line name the seats B, A, H on the left and H, A, B on the right. Supply one vacancy, upper and lower on each side with the writes determined by the exterior. The middle write starts at zero. Keep the faces parked. Each local clock counts the outer A–B exchange, inner A–H exchange and middle H–H exchange. The isolated control substitutes an electric wait for the last exchange. Electric terms always act. The extra count changes the [three-home calibration](../rest_reference/additive_clock.md).

Let V embed the 36 input orders in the 90 joined orders. Let K be the sum of the two isolated sweep generators. For each half choose its six phases in [0,2π). They run from .206649 to 3.434944. The positive visit generators have total norm below 3.65, so continuation from zero duration gives the same six values. Measure K/8 as a yes probability by reading the two stationary labels and randomizing. This requires calibrated selectors on the isolated copies. Preserve alternatives throughout every free interval. Use fresh releases for each terminal test.

| Reading | Plus launch | Minus launch |
|---|---:|---:|
| Isolated price, radians per sweep | 3.764598 | 3.686465 |
| Joined odd sign on seats 1 and 2, count 4 | .390621 | .439185 |
| Joined lower at seat 1, count 5 | .326673 | .343238 |

The complete first-sweep terminal readings in the receipt agree within rounding on both arms. Each odd reading uses the exchange including its write. Seats 1 and 2 are 1557806145 and 1557806147. Absolute error .0001 per probability still resolves all three differences. The supplied mixtures and settings were selected by the calculation below. No natural occurrence or detector resolution is assumed.

## What can be ruled out?

Try to reproduce the isolated mean on **all** inputs by a conserved joined mean plus any linear combination of the following terminal means. Allow arbitrary coefficients and an offset.

* At each stop from release to count three allow any coherent test of the inner four seats conditional on the two outer labels. This includes the full diagonal record of every cut.
* Also allow either outer exchange sign, including when the corresponding link waits.

This includes the active and switching costs of the first sweep. Use separate copies for these questions. Joint histories, coherence across outer labels beyond the named signs, later probes and a coherent comparison of the two arms are outside this class.

Stack real and imaginary parts of Hermitian matrices on the input space. The following 374 columns X span the proposed comparisons.

1. Compress 89 of the 90 stationary projectors of the joined sweep U by V. The minimum chord between eigenvalues exceeds .00038. Thus every conserved Hermitian operator is diagonal there. The identity below recovers the omitted projector.
2. At count zero use nine blocks of size four for the outer label pairs, giving 144 Hermitian directions. At count one pull back the same block questions, omitting one diagonal for each of the nine pairs of H labels. Each such pair indicator survives the first matching and is already available. This adds 135 columns. Until the next outer visit the outer labels are unchanged. Hence all later inner effects through count three compress into these blocks at count one.
3. Add the two outer signs at counts zero, two and three. At count one each outer sign follows from its initial value and the change of its own cut price. The sum of that link's electric and exchange terms commutes with the first visit. Disjoint exchanges leave that cut fixed.

Subtract the orthogonal projection of K onto X to obtain T. The identity belongs to X, so T has trace zero. Its positive and negative parts have equal trace. Normalize each part separately to prepare the two mixtures. Every proposed comparison then has identical expectation on them. This includes every complex whole-sweep return at any integer delay. The isolated difference exceeds .077, forcing at least .0385 error on one input for any proposed formula. Even a nonlinear function of this collection of means cannot give both answers.

## Would a different choice of whole turns work?

Allow twelve arbitrary prices, one per isolated ray on each half. The only price vectors in the span above are constants on each side plus **one common coefficient** of the sign under interchange of vacancy and upper. To see sufficiency, sum the six pair transpositions of the four neutral ranks on the joined guide. This commutes with every visit. Compression gives the sum of the two within-half interchanges plus twice the identity. Two cross pairs have identical labels and the other two leave the input inventory.

For necessity, let F map prices to the sum of local projectors. Let Q have orthonormal columns perpendicular to those three directions. For B = [X, FQ] the calculation factors

    Bᵀ B − .0000002 I − .006² diag(0₃₇₄, I₉).

The absolute row residual is below 10⁻¹⁰. Thus all 383 columns are independent and the norm of any image is at least .006 times the length of its last nine coefficients. Allow 10⁻⁸ total operator error in B including the computed basis. The minimum singular value exceeds .00044 before this perturbation, leaving a factor greater than .0059. The first and fifth local rays have the same interchange sign. Their prices differ by more than 2.35 even allowing arbitrary whole turns. On each side their distance from a common price is at least 2.35/√2. The combined distance is at least 2.35. Dividing the resulting matrix norm by √36 shows a miss above .0023 radians on some input for **every** such lift.

The separate factorization for X gives minimum singular value above .00299. The computed T has norm below .194, projection residual below 10⁻¹⁰ in XᵀT and each part has trace above .48. Under the same matrix tolerance its projection into the exact null space changes it by less than 10⁻⁶ in Frobenius norm. Projection onto positive matrices is nonexpansive in that norm. Conversion to trace norm costs at most six, and normalization costs at most twice the reciprocal trace. The resulting error per probability is below .000026. These are numerical conditions on the construction. Exact equality refers to the projected mixtures, beyond what finite frequency resolution alone can establish.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -W error -m "$p.local_join" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_local_join"
~~~

Omit `--mounted` to use the deposited wiring.
