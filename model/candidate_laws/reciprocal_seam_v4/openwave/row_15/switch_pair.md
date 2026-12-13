# How much work does one cycle of contacts do?

**Two isolated preparations have identical local readings and exactly the same sweep phase. Opening the bridge gives net work .009519 on one and .033997 on the other.** One electric answer predicts the whole difference. The extra cost during the bridge visit is much larger. The two comparisons answer different questions.

[Predicted readings](switch_pair.json) · [Calculation](switch_pair.py) · [Checks](test_switch_pair.py) · [Continuous action](bridge_path.md) · [First contact of two signed fragments](../row_13/bridge_cost.md)

## Three counts and one cut

Use the [six-holder guide](local_join.md#what-the-holders-compare) from 1557806156 to 1557804864. The wiring comes from Level 202, radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are simulated preparations with the same exterior, retained writes and parked faces. Each holder counts the outer matching A, the inner matching B and the central bridge or electric wait. Stop fresh copies for separate questions. Keep every attempt.

Take the three [isolated lines](test_bridge_endpoint.py) L, M, H odd under swapping upper and vacancy, in increasing local phase order including the third wait. Their zero-based indices are 1, 3, 5. Use the same local preparation on the mirrored side. At release read the chance that the inner seat carries the lower on each line. These are .267933299, .548480444 and .183586257 respectively.

For distinct lines i and j with rates x and y, prepare

    (i⊗j + exp(iφ) j⊗i)/√2.

Both halves always have one lower, one upper and one vacancy at release. The input requires orthogonal calibrated lines, aligned copies, a relative phase and no branch mark. Each marginal is the same equal mixture for every φ. The isolated sweep gives the common phase of the two products, so those comparisons alone cannot distinguish the sign. The erased control keeps an unread mark of the product order.

At count two ask for the odd sign under the central exchange, including its write. At count three on undisturbed copies holders 1557806147 and 1557806144 ask whether their common cut has become nonzero. Waiting gives zero. Independently reconstruct the first active mean H_A at release and after count three from all five squared cuts in thirds divided by 108 and π/2 times the two outer odd frequencies.

| Lines and setting | Odd at 2 | Transfer at 3 | Extra visit cost | Net work |
|---|---:|---:|---:|---:|
| L,M plus | .233669 | .114226 | .367047 | .009519 |
| L,M minus | .454103 | .407960 | .713304 | .033997 |
| L,M erased | .343886 | .261093 | .540175 | .021758 |
| L,H phase π/3 | .307542 | .151885 | .483086 | .012657 |

The last relative phase was withheld from the exploratory sign comparisons. Its prediction uses the same two local settings for those lines and no coefficient fitted to a joint outcome. The receipt scales readings by 10⁹. Each stop lists five squared cuts divided by nine in [link order](local_join.py), the two outer odd probabilities and H_A. Twice the cosine is zero for the erased arms.

## From the separate readings to the joint work

Within odd parity, a lower on the inner seat leaves the unique antisymmetric neutral pair. The squared overlap of the two projected local lines therefore equals xy. Just before the bridge their probabilities agree with the initial values because the isolated third wait is diagonal and each line is stationary under the full isolated cycle. Thus with c = cos φ, or zero after erasure,

    both lower = xy(1+c),       exactly one lower a = x+y−2xy(1+c).
    odd = 1/4 − (x+y)/8 + 3a/8,
    T = a [g sin(w)/w]²,       g = π/4,     w² = g² + (1/24)².

Indeed only equal labels can return to the initial half inventories under exchange. Conditional on two neutral inner seats their labels coincide half the time by the two antisymmetric factors. The odd probability is half the probability of unequal labels. Only one lower facing a neutral can change the cut. Its full exchange changes the electric price by 9/108, so the [two-alternative rotation](../../SPEC.md#the-local-comparison) has detuning 1/24. The extra incident cost relative to a wait is π/2 times the odd rate.

The **net** change of active mean includes all switches A to B to bridge to A. Each generator preserves its own mean during its visit, so the changes telescope to final minus initial H_A. Let D be the squared middle cut divided by 108. The last visit times the adjoint electric wait acts only through this cut and the central exchange. Both commute with H_A−D since all other cuts stay fixed and the two outer exchanges are disjoint. Consequently H_A−D has exactly the isolated terminal distribution. In isolation the middle cut stays zero and the preparation returns. In the joined trial D is 1/12 on transfer and zero otherwise, giving

    net switch work = mean H_A(final) − mean H_A(initial) = T/12.

In fact H_A and D commute. A supplied joint spectral reader could subtract D from the final H_A on each copy and recover its entire launch distribution. This predicts a distribution on separate trials without assuming any unmeasured initial value on the same run.

At absolute error ε on each local rate with exact settings, a changes by at most 6ε, the odd prediction by 2.5ε and T by 3ε. At ε = .0001 on every individual terminal rate too, the measured work error is below .00072 using the seven terms at both ends. This distinguishes the L,M sign difference. Phase and preparation errors must fit the budget or be propagated separately. On the [twelve-holder guide](switch_signed.md) an adjacent active exchange changes the balance. The comparison here prices switches in the ordered action. It identifies neither an independent work receiver nor a conserved mass of the pair.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -W error -m "$p.switch_pair"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_switch_pair"
~~~
