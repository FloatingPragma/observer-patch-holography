# Can extra field energy stay hidden on the three faces at 664?

**With the same charge at each owner, any nonzero field displacement confined initially to those three faces changes an outside electric reading within two counts.** This tests a possible field contribution to the [catalogue lead](../reciprocal/README.md). The comparison also detects a random circulation with zero mean. Unchanged outside averages alone would miss it.

[Local geometry and readings](readings.json) · [Calculation](measure.py) · [Collider check](check.mjs) · [Tests](test_escape.py)

## Three contacts, two appointments

Add 1553752000 to each short address. Use release `20261203-electric-seams-v1`, run `level202-r7904`, block 1486, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The [archived opening](../../../../light_balance/support/README.md) fixes the geometry, loads and charges. These are new calculations on replicas. Use the [declared field step and clock](../../../../../../SPEC.md#declared-construction), sharp calibrated outward sums, quiet matter and matched continuing records from release. The core consists of 15 seams around the three hexagons touching 664. Outside means a seam or face beyond this set. A boundary owner can help read an outside seam.

Compare with a reference on the same contacts. First assume the difference in incoming electric and magnetic readings vanishes outside. Use the following three outward signs, with the peer reporting the opposite, on fresh copies after one and two counts.

| Seam | First difference | Second difference |
|---|---:|---:|
| 971 → 969 | x/9 | (75x + 5y + 10z)/405 + u/27 |
| 1019 → 1016 | y/9 | (71y + 5z)/405 + v/27 |
| 644 → 647 | z/9 | (5y + 75z)/405 + w/27 |

The 13 unchanged outward sums leave exactly three independent electric differences. Write them as the sum of oriented core boundaries with coefficients x,y,z in slot order at 664. Write u,v,w for the initial magnetic differences per unit area. The table has determinant 1/3¹⁵. Silence forces all six differences to vanish. A magnetic change (1,−1,0) evades the first appointment and gives (1,−1,0)/27 at the second.

The replay follows reciprocal slots across abstentions, joining native faces and retaining their full areas. It includes the three core faces, all eight neighbouring regions and the far side of 971–969. Only the core and its neighbours can have a magnetic difference after one step. The second reading needs only the two sides of each receiver and the first electric readings on their boundaries. The resulting 12 faces and 70 seams suffice for these predictions. Closing all the neighbours instead gives six zeros. The Collider's exact `SphereField` checks all six columns.

## Work and correlations

On fresh copies, book 644–688 then exchange the same ends along the rest of the hexagon, restoring all relays. The ten exchanges return every label and write −1 round the first face. Reverse their order for +1. The native check uses one representative colour label at the six positive sites. With equally likely signs independent of the reference, every mean is unchanged. The extra first variance at 971–969 is **1/81**. The added field work is **1/6** in squared-reading units divided by 36.

For the work test subtract the same calibrated stationary gradient for the sharp charges before forming products. Its inner product with every divergence-free change vanishes. Its circulation vanishes too, so the subtraction leaves work differences unchanged. For comparisons with identical means everywhere the common offset cancels from the products directly.

Assume identical exterior second moments **and identical mixed moments between core and exterior** of the residuals at release. The difference of symmetric second moments then has support only in the six core directions since residual electric readings have zero outward sums. With response H from the table, the output moment difference is ΔS = H ΔS₀ Hᵀ. For core work matrix W, the added work is the entrywise product sum of ΔS with H⁻ᵀWH⁻¹. The [record](readings.json) gives that matrix. Entry errors at most ε in ΔS contribute at most 603.21ε to work, with exact calibration.

Use the [independent pointer comparison](../../../../../row_04/local_copies/README.md#two-independent-meters) on fresh copies for each product. Take diagonal readings with the first pointer only and subtract its calibrated noise. Two centred pointers with zero symmetric position–momentum covariance recover each symmetric cross product despite the first disturbance. This uses the declared scalar commutators and supplied linear meters. No simultaneous sharp readings of incompatible quantities or sampled error bars are claimed.

**Why the mixed moments matter.** Choose a fair common sign on exterior magnetic readings (1,−1/2,1/4) on faces 8,9,10 in the file's zero-based order. Either leave the core alone or add that sign times (0,1,−1) there. Both preserve total magnetic flux. The six responses reverse together, leaving all their products unchanged while adding 1/18 of work. The product of the incident face 8 reading with the second 1019–1016 reading changes from −1/54 to +1/54 above a common ground.

## A larger comparison removes the mixed-moment assumption

Read the 22 listed exterior seams at counts 1 and 2, the three receivers also at 0 and 3, and one calibrated exterior magnetic reading on face 5 at 2. Use the same paired meters. Keep the 13 sharp outward sums fixed. At each middle count subtract the exterior contributions to those sums and solve the unique inner gradient. Let P be that gradient together with the measured exterior readings. For signed face columns C, area matrix A and three receiver rows T, put L = TC A⁻¹Cᵀ. The three core columns C₀ satisfy LC₀ = −I. Thus the electric recurrence gives

    (x,y,z)ₜ = 9 T(Eₜ₊₁ − 2Eₜ + Eₜ₋₁) + L Pₜ
    Eₜ = Pₜ + C₀(x,y,z)ₜ  on the core.

Three electric changes on 968→644, 664→996 and 688→664 recover the three magnetic readings at count 2 by successive differences from face 5. The tests verify this linear recovery on every local input column including boundary inputs from omitted faces. Consequently the exterior means and paired products determine the inner terms of the conserved work (E₁·E₂ + B₂ᵀAB₂)/36 with symmetric products, even for correlated fluctuations. A total excess claim also needs the exterior work terms.

The charge premise is essential. A unit potential drop at 664 gives a stationary gradient of price 1/12, silent at all three receivers. It changes the central cut by −3 and three neighbour cuts by +1 each. These comparisons test compact field differences at fixed charge. They leave the price of the charged single itself open.

From RER, omit the Collider path to use saved geometry alone.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.transport.transfer.escape
python3 -B -W error -m "$m.measure" ../large-defect-collider
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_escape"
~~~
