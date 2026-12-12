# Can one group still affect the readings of another?

**Yes, on both prepared releases.** A late choice made entirely within one group changes the signed electric reading at a second group. After the choice only ordinary quiet services and free field updates are needed. A shared preparation alone, without a live channel, cannot transmit the choice.

**Taking three locally intact groups beyond this detector's reach costs extra field work.** At a sensitivity of one part in 200 of the transmitted charge contrast, five of 786,225 possible placements lose every detectable link across some proper split. We priced all their charges and all exterior probe locations. The following bounds allow complete loss of exchange contrast, arbitrary correlations among the groups and even disclosure of every material label.

| Prepared core | Mean work at release | Least work with a silent cut | Excess above release | Individually protected sharp inputs |
| --- | ---: | ---: | ---: | ---: |
| Neutral | 0.58054330 | 0.58843460 | >0.00789130 | 59/81 |
| Positive | 0.59301569 | 0.59566829 | >0.00265260 | 48/81 |

The test detects a **continuing electric response**. It does not establish mechanical attachment. Distant independent matter sharing the same responsive field can pass. [Dispersing one group](dissolved/README.md) permits two locally silent endpoints at 7/18 and 5/9 field work with the same probe. One exchange connects them. A route from the original preparation is still open. The resolution was chosen after a pilot. Both work gaps disappear for a sufficiently coarse comparison.

[Design history](DESIGN.md) · [Calculation](study.py) · [Exact prices](receipt.json) · [Signed observations](traces.json) · [Independent checks](test_response.py)

## The observers and the local choice

Take the [released groups](../uniform_release/README.md) at (6,20,9), (10,11,36), (37,39,78) with probe 7 for neutral. Interchange 7 and 9 for positive. The [source herald](../uniform_source/README.md) including the specified probe occurs with probability 1/108 on the prepared tips and services. Each group has two colour readings of +1 and a weak reading of 0 or −3 in thirds of the calibrated unit. A separate occupancy comparison distinguishes a 0 weak reading from vacancy. Group charges are +2 or −1. The balancing probe reads 0 or −3. Each of the 81 assignments has the same probability on that release. At an endpoint allow any three disjoint connected triples anywhere, any grouping with those local inventories, and the matching probe at any remaining owner. Identify the groups before testing a link.

Use the signed current calibration of the [Collider catalogue](https://ldc.floatingpragma.ai/catalogue.html#booked). On a fresh copy, find the weak stock locally. After preparation and any free wait, choose at random to put it at y or x in the sending triple. Use the unique internal path of at most two whole exchanges, all before the next field comparison. The two settings differ by a pulse of 1 or 4 raw units along x to y, according to the weak charge. This follows by adding the signed exchange writes along the path from the original weak site. Any common part cancels. The local operation never crosses the sender's boundary.

At a receiving triple, read one outward incident seam or sum the signed readings along an internal path. The receiver chooses its setting independently of the sender's bit. Nobody outside the sending triple moves a stock. Compare records afterwards. On matched copies in each transmitting charge class subtract the mean for x from the mean for y, then divide by the transmitted contrast. Every class gives the same normalized difference. All positioning, timing and field measurements here are commissioned. The work comparison is taken **before** these terminal probes. There is no detector-work bound.

For example, when the positive group chooses 20 versus 7 through 6, observer 11 listens toward 8. Neither endpoint belongs to the sender. The normalized difference is zero before field evolution and −1/9 one comparison later. The weighted reading below is −0.1343956083. Observer 8 reads the opposite. Reversing the local choice also reverses the sign. Omitting the difference gives zero. [Direct replay](listen.mjs) uses the Collider's integer field arithmetic. There is no exchange analyzer or shared ongoing control between groups. The participating observers compare equal counts of their own continuing records under [c2, c3 and c6](../../../SPEC.md#declared-construction).

## Separating a lasting response from a pulse

Write D for outward incidence, C for oriented face boundaries and A for face areas. Let G invert DDᵀ grounded at one owner. The unit difference impulse p on the sender path has Dp = eₓ − eᵧ. Let l be the listening path with Dl = eᵤ − eᵥ. The persistent component of the normalized signed difference is

    L = lᵀ Dᵀ G D p = Gᵤₓ − Gᵤᵧ − Gᵥₓ + Gᵥᵧ.

This is also a mixed difference of the minimum electric work. With balanced dipoles a = Dp and b = Dl, write W(q) = qᵀGq/18. Then

    W(q+a+b) − W(q+a) − W(q+b) + W(q) = L/9.

Single-group energy offsets cancel. The second dipole in this identity is a calibration. Listening requires no second physical transfer. L can have either sign. Its magnitude alone gives no direction of force.

**Finite readout.** On different copies sample n from the sum of ten independent uniform counts in 0 through 23. Equivalently average readings at all 231 counts with those weights. No copy needs more than 230 additional comparisons. Linearity cancels the incoming field between the two settings, including any common radiation or correlated background. No stationary field assumption is needed.

For the difference pulse, the electric recurrence has initial columns I and I − H/9 with H = CA⁻¹Cᵀ and recurrence coefficient 2I − H/9. On the zero modes it is constant. The chart has rank C = 26 and DC = 0, so those 79 modes are precisely the gradients. On a moving line of eigenvalue λ the multiplier at count n is

    cos((n+1/2)θ) / cos(θ/2),     cos θ = 1 − λ/18.

The [exact spectrum test](../contrast_floor/measure.py) gives 1.1 ≤ λ ≤ 9. Thus sin(θ/2) ≥ 1/6 and cos(θ/2) ≥ √3/2. A 24-term uniform average of exp(inθ) has magnitude at most 6/24 by geometric summation. Ten independent counts give the tenth power. The two paths each have norm at most √2. Orthogonal projection bounds the absolute bias by 3(6/24)¹⁰ < 0.000003. This is a model prediction for means. A sampled experiment would need simultaneous errors within the additional allowance of 0.00005 per normalized difference.

## What it costs to lose a link

Use the largest absolute L for a pair of triples over all the settings above, in either direction. Call the pair linked if this exceeds 0.005. Across three groups some proper split loses all links exactly when the **middle** of the three strengths is at most 0.005. Each launch has all three links. The smallest pair strength exceeds 0.2917 neutral and 0.1343 positive. The [cheaper disconnected joint preparations](../uniform_release/AUDIT.md#control-with-the-same-single-owner-frequencies-and-three-way-coherence) also retain all three links. The [selected positive split](../coherent_exit/overlap/common/attainable/README.md) has already lost its third local aperture by moving 78 to 79. The present test keeps those two outcomes distinct.

There are 183 connected triples. Enumerate every disjoint set of three. To include all middle strengths up to 0.0055, take each possible isolated group and every disjoint pair of its two sufficiently weak partners. The resulting eleven entries in the [receipt](receipt.json) include all five below 0.005. The largest qualifying strength is 0.004925315 rounded up and the next is above 0.005147846. The finite bias and the stated additional error cannot change the cut verdict. An independent check uses a different ground, the resistance identity and direct enumeration of every triple of apertures and all its cuts.

For every surviving placement minimize W over all 81 assignments and all 71 positions of the exterior probe. The [completed square](../unconditional_breakup/PROOF.md#static-endpoint-comparison) bounds the field contribution above the common vacuum below by W for each sharp assignment. Distinct charges label orthogonal material records, so arbitrary phases and mixtures cannot reduce the bound. Both minima occur at (0,12,16), (40,43,56), (44,48,51). These are static lower prices. A booking sequence achieving them is a separate question.

* At unchanged mean field work, retaining three local groups throughout the endpoint ensemble guarantees a detectable connection across every cut on at least 3.09% of neutral and 1.01% of positive trials. Indeed all trials cost at least 1/3. If F is the silent floor, the connected fraction is at least (F − mean)/(F − 1/3). This small guarantee covers uncontrolled redistribution across copies.
* With the [earlier per-input budget](../unconditional_breakup/README.md), add 0.000001 and the certified release residual squared divided by 18 to each sharp gradient work. The counts in the table have that upper bound below F. No such input can finish entirely in silent placements on this ledger. The other inputs have no certified route from this calculation.
* Ordinary primary services on these singles and vacancies preserve all material readings. Free field updates preserve the work and the choice response. Thus the comparisons apply after any specified free wait on this chart. A disconnected control also persists on quiet service.

## Controls and limits

At ideal persistent-component sensitivity **0.005477954558000476** rounded to 16 decimals, the first cheaper alternatives enter for both classes. For instance (5,7,21), (40,52,56), (44,48,51) have prices 0.49198144 neutral and 0.52148903 positive rounded up. A threshold of 0.0056 admits this control even with the stated error. If receivers read only internal paths, the two bridge seams in (0,12,16) give no such response at all. Listening from 0 toward 3 detects 0.06368827 from a local choice between 7 and 20. The internal-only instrument misses that link.

Allow loss of the local apertures and a [screened two-star control](../unconditional_breakup/PROOF.md#static-endpoint-comparison) costs exactly 1/3. The tests verify that those two controls admit no covering by the three required groups. Neither the inertial reference nor the positive and neutral profile comparison of [OW-14](../../row_14/independent_mass/README.md) follows from this response. The sphere, charged inventory and field ledger are supplied. Nothing here identifies a physical light flavour or rules out breakup with changed inventories or an intact source held apart while both sides still share electric fields.

## Replay

From the reverse-engineering-reality root with NumPy, SciPy, SymPy, NetworkX, Node and the sibling Collider checkout, run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_13.local_response
python3 -B -m "$m.study" --archive
python3 -B -m "$m.replay"
python3 -B -m unittest "$m.test_response"
~~~

Omit `--archive` to use only the committed sphere and receipts. The [trace reader](replay.py) reconstructs the chart separately in the Collider, uses exact integer steps and rounds each output down to 10⁻¹² before weighting and again at the end. The [tests](test_response.py) also check both weak charges at all initial and final positions.

These are commissioned comparisons on the complete Level 1 sphere of release `20261203-electric-seams-v1`, seed 2026120113. The mounted manifest SHA-256 is `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The archived Level 202 witnesses do not supply these preparations.
