# Can the receiver simply subtract the supplier's work?

**For one donor a particular allocation gives the same 7/24 across twenty controls. Two other donors defeat every allocation of this kind.** They deliver the same lower at 665 through the same entrance. Even if the receiver keeps whichever fraction it wants of each crossing's change in field energy, the resulting intervals are disjoint.

[Calculated records](readings.json) · [Replay](measure.py) · [Independent checks](test_boundary.py) · [Matched receiver experiment](../README.md)

## Which part to give the receiver

Take the [same preparations and clock convention](../README.md) on Level 202 footprint 79044661257994. Add 1553752000 to each address. These are simulated controls on release 20261203-electric-seams-v1, run level202-r7904, manifest SHA-256 c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac. Keep the receiver's original six labels. One lower, three colours and three uppers occupy the seven supplier positions. Both regions start neutral. The receiver exchanges its upper at 665 for the supplier's lower, with the same total load at each site after delivery.

Before and after, peers compare signed electrical readings. Subtract the circulation by projecting the measured turns onto the three closed faces. This separates stationary work from the freely evolving part without a thermalization assumption. Assign every internal link to the receiver and every exterior link to the supplier. The receiver keeps a fraction between zero and one of each crossing's **change** in stationary squared reading divided by 36. In order the crossings are 664–667, 664–996, 666–689 and 996–1016. This tests a class of accounting rules. The material energies and the controller bill are not supplied by this procedure.

## A successful calibration and a failed transfer

Hold the donor at 644. Vary the three colour positions among the remaining six outside sites. For a common price t, elimination on the first three rows of the [matrix](readings.json) gives the four fractions

    28t − 43/6,    arbitrary,    140t/3 − 227/18,    28t/5 − 49/30.

The first fraction must be at most one and the last at least zero. Together they force t = 7/24. Taking all of the first and third change and none of the fourth predicts the other seventeen results. The second crossing has zero change throughout.

Keep the exterior colours at 644, 688 and 689. Put the lower at either 691 or 1016, with the other site upper. Bring the two participants to 996 and 1016, exchange once there and reverse the staging. The final labels and every stationary reading coincide. The two preparations have different initial fields. These controls were selected to test discrimination after inspecting the possible donors.

| Donor | Gross field work | Circulation | Stationary work, whole apparatus | Receiver after subtracting supplier |
| --- | ---: | ---: | ---: | ---: |
| 691 | 38/21 | 3/2 | 13/42 | 13/42 to 211/588 |
| 1016 | 23/42 | 1/2 | 1/21 | 43/294 to 149/588 |

Even allowing different fractions for the two trials, the gap between the intervals is **11/196**. The endpoints come from keeping all negative or all positive crossing changes. Every one of the sixteen extreme allocations is checked independently. For stationary readings bounded by three in absolute value, error ε on each reconstructed reading perturbs the gap by at most 4 × 9 × (6ε + ε²) / 36. Errors up to 1/256 electric third preserve separation. This bound is conditional on reconstruction accuracy.

## What if the receiver uses only its own outward sums?

Let D contain the six receiver rows of the divergence matrix and q their readings. The least squared field subject to DE = q is E₀ = Dᵀ(DDᵀ)⁻¹q. Every other solution adds a vector orthogonal to E₀. This gives a supplier-independent lower bound for each preparation. It increases from 19/124 to 89/186. Their difference 121/372 is **not** a lower bound for a difference of energies. Neither equality can occur on the sharp apparatus. It would require outside readings in thirty-firsts unavailable to any sharp supplier.

For a single lower at 665 with zero other specified charges the same calculation gives 1/8, 3/14, 21/80 and 35/124 as the specified region grows from one owner to three, five and six. The choice of region matters. This analysis leaves open an independent physical interaction subtraction or inertial measurement. It supplies no reason to anchor any of the four values to 511 keV.

From RER, run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.thermal_reference.current.boundary
python3 -B -W error -m "$m.measure" ../large-defect-collider
python3 -B -W error -m pytest -q -p no:cacheprovider --pyargs "$m.test_boundary"
~~~
