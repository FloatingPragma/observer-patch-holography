# Can a sharp switch store preserve collective motion?

**Yes.** Starting with one known store level, the three-charge release produces a detectable coherent comparison between the launch pattern and a touching pattern eight places away. On either alternative the store has returned to its initial level. The occupied centre changes by eight places while the signed charge centre stays fixed.

[Terminal readings](translated_price.json) · [Calculation](translated_price.py) · [Independent checks](test_translated_price.py) · [Same-order sign test](translated_three.md)

## 1 · Which displacement keeps the price?

Use the [registered three live stocks](work_order.md#2a--three-live-stocks-from-each-inventory) at mobile 220…222, holders 1557806667, 1557806666, 1557806669. They release singles 1,2,5 with charges +1,+1,−3 in thirds. Park the remaining N or P stocks as before. This is a simulated follow-up on Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Keep the 445 links, priorities and electric waits. Count aligned continuing records from the G to A switch. At G91, after thirteen rounds without intermediate observation, the entire reachable region is inside 197…243. The only G contact, 45–46, is empty.

For positions xᵢ and entering field F expand the [electric cut squares](relative_opening.md) in rungs of 1/108 radian per write. With Q=Σqᵢ=−1, the G price is

    445 F² + (2F+Q) Σᵢ qᵢ (449−xᵢ) − Σᵢ<ⱼ qᵢ qⱼ |xᵢ−xⱼ|.

Reflect every position around Σqᵢxᵢ/Q. This preserves the dipole and all pair lengths, hence the electric price for **any** common F whenever the reflection fits. The launch reflects around 225 to 5,2,1 on 228…230. Reflection around the occupied centre 221 instead costs 56 extra rungs at the actual F=−3.

At F=−3 translation by d costs −7d. At fixed left end the three touching charge orders CCL, CLC, LCC cost 0,24,56 relative to CCL. Thus among touching words at the launch price 5581 only CCL at 220 and LCC at 228 are possible, allowing either positive colour order. In fresh direct counts the latter occurs **13.837 times per million attempts** at G91, combining both colours. Touching and equal price are joint requirements. Other configurations can have the same price.

## 2a · A sign with no initial spread of switch prices

Use the [conserving lift](spread_bank.md#how-the-instrument-pays) with one store starting sharply at rung 12000. Total 17581 suffices [for every intermediate price](translated_three.md#1--why-three-initially-populated-levels-suffice). The supply, compensated phases, endpoint control and clock alignment are given. The lifted evolution appends to each final word the store level 17581 minus its G price. Leave the store unread and inaccessible to the detector. Equal-price coherences survive intact. Other price pairs lose their cross term.

Use separate copies for each row. The two extremes L,R specify two possible sites per label 1,2,5. Measure the **minus** sign of the involution exchanging corresponding sites, then read the positions. Count p for minus and L or R, and q for any of the eight combinations of sites regardless of sign, both per original attempt. As in the [eight-word comparison](translated_three.md), the site permutation preserves this panel. Use controlled adjacent booked exchanges with reciprocal writes and erase all route marks. The interference needs a calibrated degenerate control. At fixed G a separate sharp store can pay each detector permutation by shifting by the input minus output electric price. These shifts telescope and vanish for exchanging equal-price extremes. Detection and reset are additional operations.

| Positions of 1,2,5 at L and R | G price changes | p per million | q per million | 2p−q per million |
|---|---:|---:|---:|---:|
| (220,221,222) and (230,229,228) | 0, 0 | 1069.140 | 2063.288 | **+74.993** |
| (217,216,218) and (226,225,224) | +28, +28 | 226.538 | 436.675 | **+16.401** |
| (220,221,222) and (229,228,227) | 0, +7 | 1001.105 | 2167.774 | −165.563 |

For equal prices p=|a−b|²/2 for the ordinary release amplitudes at L,R. A seven-place shift instead of eight gives p=(|a|²+|b|²)/2. The panel is a product filter in the three label-position factors, and (L−R)/√2 has equal Schmidt weights across every single-versus-pair cut. Every mixture of a separate label and any correlated pair therefore has 2p≤q. Both positive signs exclude this explanation at detection. The second comparison has both footprints clear of launch. A distinguishing record of the alternatives kills the signs while leaving every word probability unchanged.

The settings were chosen after exploration. The calculation prunes only words outside backward reach of 216…230 and certifies rounding to trillionths with ball arithmetic. Tests replay the full forward cone in the two [colour symmetry sectors](fragment_flight.md). Errors below five per million in p and q each preserve all signs. The result concerns zero **net** switch payment on two specified alternatives. It leaves the peak debit, a sustained charge current, binding against scattering, the full N/P groups and rest energies open. The [OW-04 proof](../row_04/SCOPE.md) retains its original scope.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$m.translated_price"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_translated_price"
~~~
