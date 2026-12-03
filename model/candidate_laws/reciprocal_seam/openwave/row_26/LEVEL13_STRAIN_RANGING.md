# An optical ruler on the Level 13 work source

Eight of 25 local changes to seam enrollment altered the range geometry of four identified observers. At two of those settings we repeated the survey under all four stock preparations, verified the ranges on a larger neighborhood, and restored the original enrollment. Reopening each seam recovered the original journal receipts and the original readings at the same four markers. This identifies a local way of varying an optical ruler while observers still receive the work source. [Gate scan and restoration readings](level13-optical-actuator.json) · [Work source and controls](LEVEL13_STRAIN.md)

## What the observers can compare

Observer 1014049 received the four stock origins 1002002, 1002014, 1014048 and 1014240 at journal versions 1, 2, 2 and 3. Balanced changes to the stock readings gave four distinguishable preparations. The optical instrument attaches a tag to an existing receipt and forwards it only when a receiving record cites the supplying observer's previous-version receipt with the same content. Two marker observers launch independently. We admit a distance only when both return paths close and the elapsed versions agree. Each admitted length is half that return interval. [Source histories and terminal hands](../../thermal_probes/material/level13-source.json) · [Tag comparison](regional_ranging.py)

Among the 17 marker stations that received the originating report by version 3, the archived enrollment gave 202 positive tetrahedral fits. For each quartet, the six reciprocal lengths determine a Euclidean Gram matrix. A positive matrix gives the optical volume $\sqrt{\det G}/6$ and four face areas. The gate search covered the 13 enrolled seams leaving the source-complete region and 12 quiet internal seams available after preserving the work and source-preparation seams. All 25 interventions preserved the source reading. Eight changed one or more fitted volumes on unchanged marker identities. Each range comes from a version-zero launch with returns through version 12. [Survey and enrolled markers](level13-strain-ranging.json) · [All 25 interventions](level13-optical-actuator.json)

| Withheld seam | Marker observers | Enrolled volume → withheld → restored | Enrolled area → withheld → restored |
| --- | --- | --- | --- |
| 1014053–1014055 | 1002002, 1014051, 1014055, 1014061 | 2.49444 → 4.42217 → 2.49444 | 15.49193 → 21.60237 → 15.49193 |
| 1002009–1014054 | 1002009, 1014048, 1014055, 1014062 | 3.87298 → 4.30762 → 3.87298 | 20.77196 → 30.58572 → 20.77196 |

Area is in squared journal-version length units and volume in cubed units. The first seam changed only one of the six half-returns, from 2 to 4. The second changed two readings, from 2 to 4 and from 4 to 6. Its 11.222% increase was the smallest relative volume change among the 247 changing fits, and its absolute change was also the smallest. In each intervention all four source preparations gave identical tag geometry. Restoration repeats the initial enrollment and load preparation. A continuous compression of the material during one evolving protocol would require additional measured work and proper-distance readings. [Independent checks on both halos](level13-optical-actuator.json)

## What would establish proper regional strain

An interior observer can independently test a tetrahedral fit by reporting four ranges, one to each vertex. The measured squared ranges must give a point in the tetrahedron's affine span and strictly positive barycentric weights. Of 3,788 complete assignments on the archived enrollment, none placed an additional surveyed observer strictly inside. For the 247 changed fits, all eight withdrawals together gave 3,829 complete assignments and again zero strict interiors. The fine control had one originally booked pulse hand at vertex 1014048. Its independently ranged probes gave 20 complete assignments before the intervention and 15 afterward, all inconsistent with a point in its Euclidean hull. These counts cover receivers reached by version 5 under the specified ranging protocol. [Interior census](level13-optical-actuator.json) · [Exact interior check](level2_interior_clock.py)

To use these measurements in the gravity premise, observers would need a proper clock reading tied to the optical range appointments and a measurement fixing the physical interior volume independently of the boundary optical fit. A calibrated proper-area comparison at matched proper volume could then enter the stationarity identity alongside the equilibrium work. The present changes track seam enrollment and have the same optical geometry for all four source words. [Pressure and stationarity criterion](../row_19/GRAVITY_CHAIN.md#one-experiment-joining-strain-work-and-area)

There is an explicit ambiguity even if each measured half-return is granted the interpretation of a light-travel distance. A smooth change of metric scale across a tetrahedron can preserve every light-travel time, every vertex clock and the enclosed proper volume while changing the proper boundary area. At fixed proper volume the derivative of the fractional area with respect to the deformation parameter is 1/6 in the exhibited family. An independent clock or spatial survey sampling the deformation would discriminate those descriptions. [Derivation and admissible metric family](README.md#two-proper-area-assignments-for-the-same-readings)

## Reproduce

Place the registered Level 13 material manifest and its first shard in a local directory as `manifest.json` and `00000.jlh`. Run from the RER checkout with Python, NumPy, SymPy and a C++17 compiler. Prefixes on two local neighborhoods, with radii 30 and 31, cover the complete finite domain of dependence of the reported tags. [Archive links and source authentication](LEVEL13_STRAIN.md#source-and-cost)

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.level13_strain_ranging --cache /path/to/shard-directory --verify
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.level13_optical_actuator --cache /path/to/shard-directory --verify
```
