# What does the field remember when a vacancy receives the charge?

**The three filled vacancies give a conserved field contrast of 9. An intact double gives exactly the same contrast and the same readings away from the source.** The sign and size of the crossing predict a second reading, including a sixfold difference between two receivers. Neither receiver needs a rest energy to make that prediction.

[Native replay](field_anchor.py) · [Five readings and controls](field_anchor.json) · [How the five were selected](../catalogue_balance/README.md) · [Definition of the field comparison](../../../SPEC.md)

## Compare the two ends, then check a separate seam

Use the five negative sources in the 14 disjoint Level 202 appointments of release
`20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
The replay checks the mounted blocks against the hashed Collider directory. At all five contacts the first owner ends with load one and charge −3 thirds of e, the second with load one and zero charge. Both report reciprocal changes. Three first owners were vacant. Two already held a double of charge −3.

Take a matched comparison with the same incoming field and all other writes held fixed. Let δ be the first owner's change toward the second. Compare with withholding that write. Only δ and the aperture geometry are needed for the predicted first free step. The changes at formation are archived. The next readings are computed follow-ups under the registered field step.

| First owner | δ | Corners on either side | Predicted change on forming seam | Separate observer → peer | Change on that seam |
|---|---:|---:|---:|---|---:|
| 1360041109 | −3 | 6, 6 | −7/3 | 1360041108 → 1360041111 | 1/3 |
| 1553735749 | −3 | 6, 6 | −7/3 | 1553735754 → 1553735801 | 1/3 |
| 1553752664 | 0 | 6, 6 | 0 | 1553752666 → 1553752667 | 0 |
| 1610475689 | −3 | 36, 18 | −17/6 | 1610475604 → 1610475636 | 1/18 |
| 1610482534 | 0 | 6, 12 | 0 | 1610482533 → 1610482535 | 0 |

For a seam on only the first rim, oriented along that rim of K corners, the change in thirds is −2δ/(3K). The source seam adds both rim corrections to δ. This follows from the step of 1/3 and face area K/6. Only the two rims see the initial difference. The replay reconstructs their joined corners and checks both predicted readings against the Collider's independent rational step computed over all active edges of those rims. Exterior faces have zero magnetic difference at that kick. The truncated chart suffices for this one step only.

## The calibration and the control

Let X denote the incoming field readings, D the change on the one physical seam, and Q the conserved quadratic form of the registered step. Since the free step is linear, the **difference** evolves under the same step. Its Q is δ², independent of X, and stays so on the full chart while both arms evolve freely. The localized divergence difference persists at the two ends because each changing rim closes. Individual seam readings spread. Two disjoint writes have Q = 18 for their combined difference. If 9 is called 511 keV, 18 is called 1,022 keV.

The **change in Q** is different. For incoming electric reading F and zero magnetic reading it is Q(X+D)−Q(X) = δ²+2Fδ. With δ = −3, openings 0 and 3 give +9 and −9. These are separate incoming preparations. Inferring a deposited energy from the contrast requires an independently justified baseline and an energy scale.

Even on the identical opening there is a decisive control. At a vacancy beside a double, both strict coins allow the negative single to occupy the vacancy. A booked full exchange on a matched copy moves the entire double there. Both give δ = −3. Every later free field reading agrees by induction, including both readings in the table. The [vacancy guard](../catalogue_balance/README.md) distinguishes the double. Conversely, the other strict outcome also makes one negative single and one neutral single but leaves the negative charge at home and gives δ = 0. The two unchanged sources illustrate that case with the ends reversed.

This excludes the one-write contrast as a rest-energy identifier on these operations. The field comparison measures a transfer. A rest calibration still needs an energy sensitive to the localized excitation after accounting for the supplier and the transfer.

Run from this directory with the release mounted and the matching Collider checkout.

```sh
python3 -B field_anchor.py /path/to/large-defect-collider --verify
```
