# Does a minimum-work rule fix the mass order?

**The answer depends on whose charges the observers include.** Keep the same prepared nine, the same calibrated work and the same three outside addresses. On both layouts the least work required by the nine signed readings is greater for N. Requiring the surrounding readings as well reverses the order. Both assignments leave nonnegative remainders on **every** sharp record, including when the field carries extra radiation.

[Exact calculation](check.py) · [Bounds](floors.json) · [Independent current solve](test_floor.py) · [Parent comparison](../README.md)

Use the [camera preparation](../../camera_release/README.md) with an upper return for N or a negative unit for P. Each chosen class is heralded on 1/3456 of the admitted inputs. On fresh copies the nine owners sum their signed outward readings. Keep all 81 charge records per class with their original weights. These simulated tests use the two overlapping Level 202 enrolments. They add no new archived births.

## One rule on both classes

Include the nine sites and every surveyed neighbour within d enrolled links of them. At d ≥ 1 include the external probe and require zero net charge at each other included exterior owner. Use the three [clock addresses](../../transfer_clock/README.md), then allow all eight adjacent addresses as a control. The control grants the same cuts with a moved return. No route cost or successful delivery is inferred.

Write q in raw thirds for the selected signed sums and D for the corresponding incidence rows. Keep all touching links. The [survey bounds](../README.md#level-202-results) require every missing peer to lie outside the surveyed component. Grant each missing slot an independent outward link to an unmeasured endpoint. The distance counts links within the recorded component. An unknown exterior shortcut can reduce the actual distance. Any actual continuation can use zero there if absent. The minimum over real currents is

    A_d(q) = qᵀ (DDᵀ)⁻¹ q / 18 .

Indeed g = Dᵀ(DDᵀ)⁻¹q has Dg = q, and every other solution differs by a current perpendicular to g. The [conserved work](../../../row_13/unconditional_breakup/PROOF.md#static-endpoint-comparison) bounds this cost at every quiet wait because free field evolution preserves the charge cuts and all residual squares are nonnegative. This remains a lower bound if no allowed whole-exchange route attains g.

Take the least A_d over the allowed probe addresses **for each record**, then average. This is a lower bound even if the probe was fixed. It allows a different minimizing address on every charge record, so it need not be the price of any one chosen probe. Every assigned cost lies between A₀ and the whole gradient work on that record. The table gives N minus P, rounded to six decimals. The widths are exploratory, selected after a numerical pilot.

| Included distance d | Layout I, three addresses | Layout II, three addresses | I, eight | II, eight |
|---|---:|---:|---:|---:|
| 0 | +0.160479 | +0.166016 | +0.160479 | +0.166016 |
| 1 | +0.033661 | +0.039869 | +0.063463 | +0.070707 |
| 2 | +0.012044 | +0.018511 | +0.047807 | +0.059083 |
| 3 | +0.003677 | +0.009897 | +0.041910 | +0.054279 |
| 4 | −0.003885 | +0.001090 | +0.037067 | +0.049230 |
| 5 | −0.007289 | −0.001936 | +0.034782 | +0.047464 |

The [fixed address comparison](fixed/README.md) separates the effect of additional addresses from the effect of conditioning on the charge record. The transfer clock at a fourth return checks the sign directly.

Even the first eight neighbours suffice if one asks only what extra work placing the **charged** return forces. Assign A₀ to N and the smallest A₁ to P across those eight. The additional P allowance averages 0.170410 and 0.174109. The differences become −0.009931 and −0.008094. This is a charge-dependent assignment. The table uses the same aperture for both classes.

## A single constant also suffices for the means

The [full graph bounds](../record.json) give mean gradient work at least 0.69870521 for N and at least 0.02605069 more for P on all six named comparisons. The mean nine-cut floor is below 0.606 for N and 0.446 for P. Assigning this floor plus **one quarter per net positive unit** to the nine still leaves a positive mean remainder, with the opposite order on both layouts. This last check concerns means only.

Every assignment retains the same whole work, charge, phase and pulse responses. Changing the surrounding constraints changes what the bound measures. A rest comparison still needs a reason that a particular part accompanies the identified group, independently of the probe and support. No mass or binding conclusion follows from a chosen floor.

## Replay

From RER with the [parent environment](../README.md#replay), use the deposited survey of `20261203-electric-seams-v1`, Level 202 radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Interval endpoints use 10⁻⁸ units. The tests reconstruct the full incidence matrix and solve directly for minimum currents on all records.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_14.common_reference.floor
python3 -B -m "$m.check"
python3 -B -m unittest "$m.test_floor"
~~~
