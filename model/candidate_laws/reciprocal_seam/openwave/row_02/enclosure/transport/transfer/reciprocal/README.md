# Measuring stationary energy while the transfer radiates

**On charged-lepton footprint 79044661257994, nine pairs of reversed transfers predict a stationary field increase of 1/28 at the empty receiver.** The delivery itself gives 1/28. It also leaves 1/14 in radiation. The measurement accounts for the field of the entire preparation. A material price that follows the lower everywhere is invisible to this test.

[Lead readings](lead.json) · [Acquisition](lead.py) · [Collider check](lead.mjs) · [Independent tests](test_lead.py) · [Finite proof](Prices.lean) · [Expanded apertures](readings.json)

## Use the original catalogue lead

Add 1553752000 to the short addresses here. The [archived sharp preparation](../../../../catalogue_balance/README.md) is from release 20261203-electric-seams-v1, Level 202 run level202-r7904, block 1486, manifest SHA-256 c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac. At rank 4 a double at 664 and a vacancy at 688 give a negative lower at 664 and a neutral upper at 688. The charge stays at 664. The next service at 667 is quiet. A separate booking moves the charge there and back.

On the three closed hexagons at 664 the sharp record supplies two lowers, six colours, two uppers and three vacancies. Keep 688 neutral. The other lower at 999 stays in place for the delivery. The receiver at 667 begins empty. A separate load check is essential because a double gives the same charge. The following are **new simulations** on the authenticated contacts. The archive provides charge changes. We supply the initial stationary electric gradient with those outward sums, the c5 transverse ground, the coherent booking times and detector, and the [declared record clock](../../../../../../SPEC.md#declared-construction).

## One wait in each direction

Exchange two endpoint stocks by advancing along a path and reversing every exchange except the last. This restores the intermediate stocks. Park propagation while booking. Compare exchanging just before one counted field advance with exchanging just after it. On separate copies read the two interference probabilities X and Y, and the signed electric writes w on all used links. Repeat from a fresh stationary preparation of the destination with the exchange reversed. Both alternatives have to end with the same controller records. Each observer counts the same single interval in its own continuing record.

Write z = (2X−1) + i(1−2Y). Let gᵢ and gⱼ be the two stationary gradients. Let Mᵢ and Mⱼ be any extra endpoint costs in field units, including a reversible contribution from a support. One count gives

    zᵢⱼ = exp(−iγ(2gᵢ·w + ‖w‖²) − i(Mⱼ−Mᵢ)/3) χ(w).

In the one-interval comparison the common magnetic factor cancels. The remaining electric phase follows by expanding the change of squared readings. χ is the expectation of exp(−2iγ u·w) for the incident electric fluctuations u. The [independent integral](test_lead.py) reproduces both probabilities of each of the 28 directed trials within 10⁻¹².

In reverse, w changes sign. For the same incident distribution χ(−w) is the complex conjugate of χ(w), even for an asymmetric distribution. The stationary change gⱼ−gᵢ and w have the same outward sums. Their difference has zero divergence and is orthogonal to the stationary change. Thus

    ψᵢⱼ = −arg(zᵢⱼ zⱼᵢ)/2 = γ(‖w‖² − ‖gⱼ−gᵢ‖²).

The product removes the unknown fluctuation phase and any reversing endpoint cost. A second combination, −3 arg(zᵢⱼ conjugate(zⱼᵢ))/2, gives the stationary work difference **including** the extra endpoint costs if χ is real and nonzero. Unlike the product this difference needs the centred preparation or an independent correction. The two readings use the same axes in both directions. A nonreversing controller cost needs its own calibration.

Use the prior branch 0 < γ < 0.018 and absolute endpoint difference below 3π/2 in the centred comparison. Squared writes reach at most 80. A full turn on one hexagon with all labels restored writes 54 in squared units with zero stationary change. Its product gives γ = 1/108. A second path between the same endpoints of probe 01 increases the squared write from 48 to 80. The change in ψ divided by 32 gives the same γ, without a loop or the delivery data. The simulation uses c4, so this is an instrument check. It fixes no conversion to keV.

## Two prices from nine comparisons

Partition the eight charged sites into four pairs. Group 0 is (664,999). Groups 1, 5 and 6 are (644,998), (666,1016) and (691,996). Put the two lowers at one group and a positive colour at every other charged seat. Use the six unordered pairs of groups to measure the squared distances dᵢⱼ = ‖w‖² − ψᵢⱼ/γ. The two lowers trade with two colours in each trial. Next replace group 0 by group 2, (667,999), with 664 vacant. Repeat the three comparisons involving that new group. The other three distances carry over because the difference in charge placements is identical.

Every charged site has −3 once and +1 three times. The four gradients therefore sum to zero. The [four-placement identity](Prices.lean) gives the stationary field cost for either designated group i within its quartet,

    Wᵢ = 3γ ( Σⱼ dᵢⱼ / 4 − Σₐ<ᵦ dₐᵦ / 16 ).

The [decoder](measure.py) sees only the squared writes and probabilities. It gives W₀ = 355/1008 and W₂ = 391/1008. Their difference is 1/28. The direct move 664 to 667 is absent from those inputs. This is a held comparison within the new decoder. Earlier [static calculations](../../../../light_balance/support/medium/readings.json) and [three electric readings](../../../../light_balance/support/ringdown/README.md) were known.

| Direct move | X | Y |
| --- | ---: | ---: |
| To the vacancy at 667 | 0.9938700871 | 0.5176457205 |
| Back on a fresh stationary copy | 0.9941502043 | 0.5058830185 |

The forward phase gives 3/28 of work. Its reverse separates 1/14 of circulation from 1/28 of stationary change. The field accounts for the entire observed difference to the numerical precision of this simulator. A trial charge of 1/12 for a lower **at 667** raises the inferred difference to 5/42. The same trial charge everywhere gives 1/28 because the donor loses exactly one lower. The calibration uses complete configurations with two lowers and six colours. Assigning half their cost to one lower, or assigning 1/28 to a resting electron, would invent a material reference.

## What the meter can resolve

The contrasts exceed 0.78. If each X and Y is within 0.001 of its ideal value, each measured angle differs by at most u = arcsin(2√2 × 0.001 / 0.78). The loop gain error is at most u/54. In the price difference the three common terms cancel, and the two sums of incident squared writes are 160 and 176. The combined error of the prediction and the held comparison is at most (9(6 + 16/54)/16 + 3)u < 0.024. This separates the planted 1/12 from zero. These are required precisions on probabilities. No detector counts were sampled.

## When the instrument boundary moves

Return to the [separate 1553777120 replica](../README.md). Use the single lower and three colours on the direct neighbours of site 0. Group indices here label single sites, with 2 the destination. The [original detour fails](../opening/README.md) on every tested enlargement. The same one-count products work without a quiet finish.

| Active faces | Opening W | Arrival W | Predicted and recovered difference |
| --- | ---: | ---: | ---: |
| 1 | 1/12 | 1/4 | 1/6 |
| 2 | 1/12 | 97/420 | 31/210 |
| 7 | 1/12 | 329075/1735572 | 46111/433893 |

The expanded tests include the merged face of area two. A shared incident circulation and a reversible site price leave the reconstruction unchanged. A single unmatched reverse pulse moves the inferred opening from 1/12 to 5/48. A shared signed pilot of ±1 shifts the held difference by ±1/3. The mean of the opposite trials removes it. The [alternate path](test_controls.py) independently checks the gain. [An asymmetric mixture](test_measure.py) checks cancellation in the product. No result assumes the six surrounding faces exhaust the Level 202 geometry.

## Replay

From RER with the adjoining Collider and mounted archive run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.transport.transfer.reciprocal
python3 -B -W error -m "$m.lead" ../large-defect-collider
python3 -B -W error -m "$m.measure" ../large-defect-collider
d=model/candidate_laws/reciprocal_seam/openwave/row_02/enclosure/transport/transfer/reciprocal
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Prices.lean")
~~~
