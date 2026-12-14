# Can two reciprocal messages through the guards measure a change in area?

**Two preparations have exactly the same first arrival counts and colour contrasts in both directions, yet require different area responses if volume is fixed.** The receivers can still recover the changing entropy term from their own records. Even the readings *before* either message arrives suffice. They can detect the surrounding material.

[Replay](guard_messages.py) · [Rates](guard_messages.json) · [Checks](test_guard_messages.py) · [Stationarity premise](../row_26/code_stationarity.md) · [Independent electric comparison](../row_26/guard_pilot.md)

## 1 · The same openings, a new release

Use the [six-owner receipt](../../../reciprocal_seam/openwave/row_26/rim_capacity/receipt.json) after the five contacts. Vary only the four openings with birth signs 00. Their private and shared guard loads are 00, 01, 10, 11 in that order. Each single is independently uniform among its five sharp refinements. The number of single guards is j = (0,1,1,2) and the completion count is d = 5ʲ. Their conditional reference probabilities are p = (1,5,5,25)/36. In the full twelve-opening distribution this group keeps weight 36/132. The other eight openings stay unchanged. No double moves.

Verify both endpoint priorities on the actual path

    1597173373 — 1597173370 — 1597173349 — 1597173357 — 1597173359
       sender       private     birth end     shared       receiver
                 11           4            5            13

on both Level 202 cuts of release `20261203-electric-seams-v1`. Manifest SHA-256 at radius 3,000 is `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`, at 7,904 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.

Simulate the [v4 tree operation](../../SPEC.md#the-local-comparison) with held exterior. Only the four indicated links are live, with initial readings zero. The two interior contacts were quiet. The strict write at 3349 is on its other seam to 3351. Tracing that partner leaves the two weak labels with equal probability. The second birth is outside the path. The endpoints receive fresh colour probes with the same charge in either direction. Exterior readings balance each sharp launch separately and remain fixed within that trial. These are supplied local boundary conditions. The path is a tree **only after holding the other contacts**. This is no free run of the full graph, no zero-curl claim and no archived flight.

## 2a · Keep the raw answers as well as their differences

Repeat priority groups (4), (5 and 11), (13). Each participant counts continuing records including waits from an aligned release. The sender supplies red or green. The receiver starts with an independent uniform colour and asks whether it has red at the stop. Use fresh copies, no intermediate marks, every trial counted. Reverse sender and receiver on the same schedule.

The earliest influence passes along the path at counts 2,4,5,6 forward and 3,5,7,8 reverse. No earlier local red probability depends on the sent colour. In each opening the red-minus-green contrast exceeds .048 at first arrival. Denote these two contrasts by F,R. By common colour rotation symmetry the one-site colour block at each receiver is b I + C |tag⟩⟨tag| with C the corresponding contrast and b the red probability for green. Rotating the tag and subtracting the responses gives no further independent contrast.

| Conditional mixture | Forward red | Forward green | Reverse red | Reverse green |
|---|---:|---:|---:|---:|
| Reference | .206826 | .154303 | .208177 | .155513 |
| Changed | .203351 | .150828 | .207063 | .154399 |
| Uniform control | .165572 | .109452 | .170450 | .114813 |

For a precise construction stack the four opening rows 1,F,R,j into M. Set v = M⁻¹(0,0,0,1)ᵀ and take p − .04v. The contrasts are unchanged exactly by construction. The change in mean ln d is −.04 ln 5 within the group, **−.01755750 nats** on the full experiment. This gives the first variation of the required area score along the indicated displacement. The interior entropy has an additional relative-entropy correction for finite changes.

Retaining just one more probability, forward b, makes the four rows 1,F,R,b invertible. Along the invisible direction a unit change of b then requires a change of about 18.5281 nats in the conditional mean log completion count. There is a separate test of what provides that information.

**Predict every arrival rate from earlier records.** On independent copies use the reverse receiver 3373 at count 2, the forward receiver 3359 at 3 and 3373 again at 5. The abbreviations retain the last four digits. Either tag gives the same early readings. Stack their rows below 1 to get E. Multiply those four numbers by [j, forward red, forward green, reverse red, reverse green] stacked as rows times E⁻¹. This predicts the table, including the uniform control, without using arrival rates of the mixture as input. The calibration uses the four sharp load settings with their stated refinements. The tests check the mixing predictions against the simulated rates and independently propagate all sharp histories. This is an internal prediction within that family.

For just the mean j, two early rates already give a useful approximation

    −4.997700608407284 + 9.9986307213409 P₂ + 19.97785680682347 P₃.

The maximum error on the deposited calibration is below 2.2 × 10⁻⁷ by checking the four corners. With 10⁻⁶ error per raw probability on both calibration and trial, allow .000061 for j. For the three-rate predictor the absolute nonconstant coefficient sums are below 30 for j and 3.33 for each hit probability. Allow .000009 per comparison to a measured hit, including arrival calibration and readout. These are required precisions.

**Rank margin.** Exact cofactors on the rounded tables give inverse Frobenius norms below 528 for M, 456 for the one-extra-probability matrix and 487 for E. At the stated error their perturbations have norm below 6 × 10⁻⁶. Thus each remains invertible. As ‖v‖ < 3.15 the change in v is below 528 × .000006 × 3.15 / (1 − 528 × .000006) < .011. The changed probabilities remain above .059. The existence of an exact invisible direction persists. A fixed rounded preparation need only agree to the stated resolution.

## 2b · What this rules out for a spatial survey

Suppose proper area and volume are functions only of the two corrected gains, first arrival counts and unchanged [primary arrival versions and slots](../../../reciprocal_seam/openwave/row_26/rim_capacity/crossings.json). Along this mixture both are constant. If this path is admitted as a fixed-volume variation, G4 would require a nonzero area derivative, a contradiction for **any** such functions. This applies even to nonlinear combinations of the two directional gains. It does not cover rules using independently measured proper lengths, a further volume constraint, or the individual rates before subtraction. Those rates recover the material score. Equating it to geometric area would require an independent calibration.

The two arrival counts are discrete responses to appointments. They do not calibrate a reciprocal light time, physical clock ratio or bending. The comparison tests a possible area instrument and supplies no gravitational mass.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$p.guard_messages"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_guard_messages"
~~~

Use `--mounted` on the first command to verify the two original archive manifests, gateway enrolment and priorities.
