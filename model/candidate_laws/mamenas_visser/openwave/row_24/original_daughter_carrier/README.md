# Circular material, charge and neutral heat from the original release

The three cyclic clock addresses use one physical circular reference in the clear sector. Reconstructing both archived selector stocks and the accepted return block at each address gives the same material ray, with residual below **3 × 10⁻¹⁶**. The low daughter label is an address of the original selector. The clock uses both registers, and the address remains separately readable at the selector. The two records can be read separately. [Frozen design](DESIGN.md) · [Original cyclic instrument](../../../../../experiments/mamenas_visser_family_measurements/electron_prediction/cyclic_service/detectors.py)

Carry the original circular material through the archived port 8–9 seam of owner 6,396,870. Use the two saved turn settings from sweeps 2 and 1000. The circulating material is the direct carrier of the source. The axial cold receiver and electric retaining link are supplied; the original selector remains at home and the original neutral outlet keeps its two calorimeters. Every start records the source fate. On each live branch the receiver reads both regional sector values, the separately stored link and the circular projections. [Complete bank and source hashes](records.json.gz)

| Original exposure | L12 circular arrival and one neutral heat, two stations | L13 circular arrival and one neutral heat, two stations |
| --- | ---: | ---: |
| 96, held | 24,660 / 24,242 | 24,429 / 24,527 |
| 192 | 307,992 / 307,074 | 308,454 / 308,172 |
| 384, held | 2,124,817 / 2,125,112 | 2,124,457 / 2,126,687 |

The table reports the first booked turn with 8,388,608 starts per bank. The retained receiver sees the common carrier with probability **1/2** on any kept source branch, including the cold tag control. The previous calorimeter counts therefore forecast the joint rate at **3.6713%** and **3.6711%** at exposure 192. Both booked turns, both launch orientations and the held exposures agree with the finite forecast. Ordinary delivery to the matched axial receiver gives zero joint arrivals. With the unmodified archived clear receiver there are background circular clicks even under ordinary delivery. The original circular carrier stays in sector zero throughout, and the independent electric link reads exactly zero on all its branches. The archived X control transfers one signed unit on half of kept starts and reverses that sign when the launch is reversed.

The direct carrier measurement has the same likelihood at each kept selector address. Seeing the carrier and neutral heat together therefore does not turn the local orbital hit into a remote reading of the daughter address or a charge crossing. The signed charge result is specific to the enrolled clear-sector carrier and the calibrated link. [Finite carrier-likelihood and joint-record implications](CarrierRecords.lean)

The same aggregate heat effects extend to each of the four registered one- and two-product completions on all three tested exposures. For every heat branch the extension preserves the vacuum and emitted-mode effects, including calorimeter refusals. The new joined carrier and heat records cannot distinguish those completions. The direct individual counters on the extended controls report different counts and charge labels on the same kind of original admitted emission. Those counters need access to product-resolved degrees of freedom absent from the original outlet. [Extended controls and counter banks](records.json.gz) · [Original completion test](../../row_09/product_intertwiner/README.md)

**OW-24 remains Partial.** Transport of the original circular material and neutral heat is established for the staged retained contact. A transported charged daughter needs an operation that brings its address or an equivalent independently verified material tag to the remote receiver along with signed charge. Product multiplicity needs its own resolved outlet, and an irreversible lifetime needs a calibrated observation clock.

From the repository root:

```sh
.venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_24.original_daughter_carrier
(cd Lean && lake env lean -j1 -DwarningAsError=true \
  ../model/candidate_laws/mamenas_visser/openwave/row_24/original_daughter_carrier/CarrierRecords.lean)
```
