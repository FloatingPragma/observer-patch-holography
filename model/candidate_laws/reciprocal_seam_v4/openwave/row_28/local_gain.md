# Can three homes recover the gain from their own returns?

**Three sweeps suffice to recover the weight and direction of the launch. A fourth is needed for a nonnegative score proportional to the weight that vanishes on the uniform launch.** One calibrated score works in both incoming fields. No slot averaging is used.

[Numerical record](local_gain.json) · [Reader](local_gain.py) · [Tests](test_local_gain.py)

## 2a · Who measures what

Use Level 202 group 4077605815, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. Use the [six-home launch and fixed exterior](../row_26/member_duration.md) in field 0 or −1. One sweep serves 02 and 45, then 01, 24 and 35. This costs two matched continuing records including waits. The archive supplies the placement. The preparations and detector are simulated follow-ups.

After each complete sweep, homes 0, 2 and 3 (1359201938, 1359201950 and 1359203431) each record one bit indicating a lower. Combine the bits as 4, 2 and 1 in that order. Apply only the projection for this three-bit report, preserving all unrecorded alternatives. At the first 000, measure the odd exchange sign on 02 and stop. This needs a supplied comparison of the bits before the next contact. A timeout, even sign or unwanted word counts as zero for a selected odd event. All rates divide by the original number of launches. For example, `350` means 011 then 101 then 000, with odd sign at the last stop.

**Detector control.** On the equally mixed sharp launches the `350` odd rate falls by .00035112 and .00035901 if the other three homes also measure their flags after the second sweep and later hide their records. Errors below .00017 per rate resolve each change. Merely deleting those columns from a six-home journal would change the experiment.

## Three sweeps distinguish four numbers

Write X=(m,r) for the [two-mode coordinates](../row_26/response_ranges.md). The uniform slot represents intact. Every lower projection respects the splitting into uniform and perpendicular modes since it ignores which neutral slot is vacant. The turns preserve this splitting. On return only the three launch placements are possible and the odd sign annihilates their uniform component. Thus every odd word has rate c·X. Calibrate each row c on the three sharp placements and (|0⟩+i|2⟩)/√2. For a timeout first subtract its measured intact rate.

On the first sweep the charge flags determine which of the three strict exchanges moved a lower. Their probabilities do not depend on the neutral labels. In the second sweep any lower transfer on 02 changes the total number of lowers on 01. Likewise a lower transfer on 45 changes the total on 35. The next three strict exchanges preserve those totals. Distinct transfers therefore end in orthogonal charge sectors even when not recorded. The flag probabilities through two sweeps remain independent of the launch.

Returning at the second sweep requires neither transfer. Up to a scalar, 02 can repeat its neutral turn, which preserves its odd sign. A different neutral pair can turn on 45 only after the first report 3 or 7, when the original 2 and 3 neutral slots have moved there. Pulling the odd test back through that turn and the first 02 turn gives just two possible rows after dividing by their first entry,

    (1,0,0,1)   and   (1,−√3/2,−√3/4,1/4).

The opposite pure pilots with r=±(1,−2,0)/√5 and m=1 therefore agree on the entire two-sweep experiment. Their `350` rates differ by .001798 and .001739 in the two fields.

At sweep three invert the four rows for `0,70,350,770`. The maximum coordinate error is at most 1226 times the largest absolute rate error at fixed calibration. The tests also reconstruct seven held launches. Even without measuring the sign, the 343 timeout words alone have rank four after intact subtraction, with smallest singular value above .00161 in both panels.

## A common positive score

Every even word and timeout at horizon three has probability above .00019 on the uniform launch. A nonnegative score zero there must ignore all of them. For all 57 odd words c₀>.00012. The projection of c₁…₃/c₀ on (−1,−.6,.8) at field 0, or (−.7,−.6,1) at field −1, exceeds .019. Thus no nonzero positive combination can cancel the directional dependence at either setting.

At four sweeps take the eight odd words

    0, 240, 350, 770, 1110, 1530, 2640, 3550.

Stack the two calibrated four-column tables horizontally to form M. Solve Mᵀw=(1,0,0,0,1,0,0,0). Every w lies between 0 and 400. Award a click with probability w/400 on its word and zero otherwise. The resulting effect multiplied by 400 agrees with the projector perpendicular to the uniform slot within 2×10⁻¹¹ per entry, checked directly on both full launch spaces. Hence the click probability is m/400 to this accuracy. At fixed weights the error in the estimate of m is bounded by 1185 times the largest absolute error on the eight rates. The common weights use both panels for calibration. The inverse matrix has large norm, so a new calibration requires checking the weights and residuals again.

**2b · Scope.** These minima concern this specific first-return monitor and nonnegative scores with no baseline subtraction. The score gives the dependence on m used in the [scalar prescription](affine_patch.md) with a supplied normalization. It does not select a physical gain, clock, field delivery or curvature.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_28
.venv/bin/python -B -m "$m.local_gain"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_local_gain"
~~~
