# One extra reading recovers the response to a change of face weight

**G reads its link to X at the second field write.** With this one additional number the two teams can predict the response of their field action on both sides of BK. Without it, even all the electric readings at A, B and K and both receiver histories can agree for different responses. This is a minimum of one extra scalar on the matched comparisons below.

[Data](face_derivative.json) · [Launch and replay](face_derivative.py) · [Independent reconstruction](test_face_derivative.py) · [Lean identities](FaceDerivative.lean)

## 2a · Which readings are matched?

Use the active [balanced pulse](balanced_signal.md) at (0,0) with colour 2 at B as in the [clock experiment](../row_27/wake_clock.md). Level 202 r3000, shot 0, seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The registered contacts are archived. Prepare fresh simulated copies with an extra integer circulation m times the 14 oriented face turns in `LOOPS`. These preserve every initial electric reading on the ten tree links and all stock charges. Both visits on each outgoing and returning source keep their equal-price resonance. Each source transfer changes the sum of the two incident field energies by zero.

The holders align their own free field records 0 through 3, with 0 just after GA, CD and EH exchange. Match the electric histories on those three contacts, all incident links at A, B, K and the [P and Q taps](remote_balance.md). This gives eleven distinct links. Also match both integrated magnetic histories through write two. Withhold the two third magnetic readings. The AB and BK material releases after the sources return give the same probabilities on all three preparations.

| Extra turns m | 81 times G→X at write 2 | 243 times either final magnetic reading | Change in each response divided by χ |
|---:|---:|---:|---:|
| −1 | −142 | 1948 | −3897/59049 |
| 0 | −143 | 1949 | 0 |
| 1 | −144 | 1950 | 3899/59049 |

The independent check sends the electric questions backwards through the three writes, keeping both sides of each contact. For the curls preceding the last write only two backward steps are needed. The control specifies a change of preparation. No change of the area weights is made in these trials.

## Which response can be measured?

For face f take the oriented sum Cᵢ of electric answers around that face just before each of the three writes. From zero initial magnetic flux the integrated magnetic readings are bₖ=−h Σᵢ≤ₖ Cᵢ. Under the [right-end action convention](face_variation.md) the explicit derivative at fixed history, divided by the common normalization χ, is

    (1/χ) ∂S/∂log A_f = Σₖ bₖ²/A_f = (h²/A_f) Σₖ (Σᵢ≤ₖ Cᵢ)².

The [two early electric comparisons](../row_27/field_clock.md) give h²/A_f=1/9 on each side. Thus **electric readings alone** can predict this derivative using the two complete curls through write two. The held magnetic powers test the prediction. This derivative is also the variation on a stationary path with fixed endpoints. Varying a launch with a free final endpoint needs the [boundary term](face_variation.md).

## Why one more number suffices in the matched test

Use the calibrated h=1/3 and A=1 on each side. The boundary on the KB side is A→G→X→Y→K→B→A. X and Y are 1597177765 and 1597177786. X→Y is P. The only unreported term in its third input curl is **G→X** (1597177767→1597177765). Given the earlier magnetic pair, this fixes the next KB-side magnetic reading. The final measured increment on BK gives the difference between the two magnetic readings and hence the other one. This shorter method uses the earlier magnetic reports and the matched final electric difference. The full electric method above needs neither. The extra GX comparison separates successive menu entries at absolute error below 1/162, with exact matching and calibration.

For the matched histories the two last magnetic readings change equally by m/243. The [finite calculation](FaceDerivative.lean) gives a change m(3898+m)/59049 on each normalized derivative. A formula using only the matched histories would give one common answer and fail at least one control. A state-independent rescaling of the two clock rates cannot restore that missing information.

**A shortcut just for these preparations.** The oriented link 1597177772→1597177775 starts at −6 and reads −(37+m)/9 on write one. Its increment (17−m)/9 cancels a static instrument offset. An error below 1/18 identifies the integer setting and hence the difference of responses an appointment earlier. This forecast requires the specified circulation family. The GX comparison uses the boundary equation directly.

## 2b · What this establishes for gravity

The recovered response belongs to the face weights of the effective field action. Rescaling h by a common factor and both weights by its square leaves the electric inference unchanged. Neither the [measured derivative](face_variation.md) nor the material clock identifies a change of proper area at fixed proper volume. A calibrated response of a physical ruler on the same preparation is still needed to infer gravitational stress. The distinction matters even when the clock comparisons agree exactly.

Replay from RER with `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.face_derivative`.
