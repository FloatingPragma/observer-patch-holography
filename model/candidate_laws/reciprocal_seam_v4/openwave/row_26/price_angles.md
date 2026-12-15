# Can exchange readings predict the two angular moments?

**Two parity bits predict both moments. A positive sum of the freely visited exchange prices has the wrong sign as a source of the logical entropy slope.** The first comparison scores an instrument with an earlier record. The sign test uses fresh trials stopped at each contact with no earlier reading.

[Exact changes](price_angles.json) · [Calculation](price_angles.py) · [Independent replay](test_price_angles.py) · [Angular detector](angular_caps.md)

## 2a · Compare the three instruments on the same releases

Use the [nine assigned holders](price_angles.json) and [two-unit preparations](two_units.md), Level 202 radius 3000, seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. These are simulated follow-ups. Keep all trials. Supply the singlet launches, fixed exterior, matched continuing counts from before DG, sharp parity detectors and the separate angular apparatus. The five writes including waits are DG, GH, GI with BC, CD with BF, DE with AB.

* At G read GH then GI at 2 and 3, or at B read BF then BA at 4 and 5. Use the [two sharp odd bits](price_noise.md) u,v, leaving each parity subspace coherent. A turn preserves its own parity. Let C be the mean of u+2v, w the frequency of unequal answers.
* On copies without earlier intervention, read the two spin directions at the end of the sweep. Use a for the mean area fraction and V for the uniform-roll volume moment in units of 4π²R³. In the aligned detector V requires the [four-bin inversion](angular_caps.md), not direct averaging of the sampled volumes.
* On yet other copies read only one active odd bit at its own visit. Multiply its rate by π/2 for the mean exchange price in radians per continuing record. The fixed electric term has no response here.

For swaps S,T with odd projectors P,Q, the first bit dephases Q into (Q+SQS)/2. Thus the two means give C as the three-pair odd sum and w as the mean of (P−Q)². Both operators commute with the two turns. On the symmetric, mixed and alternating sectors they have values (0,3/2,3) and (0,3/4,0). The [class decomposition](class_screen.md) and the angular moments on those same sectors give, without any logarithm or entropy input,

    a = 437/600  + (151w − 137C)/1800
    V = 281/2560 + (113w − 121C)/7680.

These are finite singlet equalities. An arbitrary change within the spin labels outside the singlet need not obey them. The unmarked second price does not replace v.

## A fixed mean volume and a sign control

At either end use the combination (113,−75)/188 of its binary and ternary unit drives, with unit step 1/6000 already included. Add or subtract this perturbation from the common blank. The coefficients have absolute sum one, so the [positivity bounds](two_units.md) apply. Write δ for the derivative at the blank, exactly half the difference between arms for linear readings.

| Driven end | δC | δw | δa | δV |
|---|---:|---:|---:|---:|
| Either, read there | −113/376000 | −121/376000 | −31/7520000 | 0 |
| Either, read at the other end | 0 | 0 | 0 | 0 |

More generally δV=0 implies δw=121δC/113, δa=31δC/2260. At the uniform triple the [logical slope](tagged_action.md) then obeys

    δS = (113 ln2 − 75 ln3) δC / 339.

In the driven region δS is **positive**, about .0000036084 nats. It is a derivative, not a finite entropy difference. On the BFA drive, the exact unmarked odd-rate derivatives on all eight contacts are negative, between −.000194 and −.000049. The largest is −783203/15810048000 at CD. Even GH changes while both GHI moments stay fixed. On the GHI drive, by contrast, the DG and BF rates increase and GH decreases.

Thus no nonzero fixed nonnegative weighting of the eight unprobed exchange costs can give this BFA entropy derivative with a positive conversion. This includes a proposed spatial integral with positive fixed weights on those costs alone. Signed terms, pressure corrections, varying weights and a different energy instrument are outside the test. In particular [fluctuations and a cubic response](free_switch.md) contain more information than unmarked means.

**Resolution.** Absolute odd-rate error below .000049 on each arm resolves every sign in the BFA test. For total variation error ε on each two-bit law, the half-difference errors are at most (425/1800)ε for a and (363/7680)ε for V by the score ranges. For the area sign ε below .0000174 suffices under this worst-case bound, before adding an independent survey error. These are precision requirements, not achieved sample counts. The small drives are controls in a chosen angular dictionary. No identification of physical area, proper volume, clock gain or gravitational stress follows.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.price_angles` from the repository root and check the adjacent test.
