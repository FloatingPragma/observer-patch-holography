# Do the stationary peaks depend on geometry?

**2a · Screen localization.** Yes. In [the original comparison](PACKET.md), 25 of 26 winning fixed centres fell at or beside a fivefold corner. With a calibration from the other three allocations this fell to **3 of 26**. Using other positions in the same frame gave **1 of 26**. Several moving paths now beat the motion controls. **None passed all three tests.**

[Decoder](matched.py) · [Every path and calibration](matched.json) · [Tests](test_matched.py)

## What changed

Homes 0 and 1279 received the same active history within each unforced Level 3 settlement. The reader verifies both [inboxes](../receive.py) for seeds 1804, 2804, 3804 and 41004. It recomputes the original decisions from the delivered packets. All 26 paths, scores, controls and ranks match [the earlier file](packet.json). There are 873 active writes, including 41 in terminal fragments shorter than 32 writes.

Take the original, spatially standardized one-ring power contrast at each corner. Group corners by the sorted cosines of their angular separations from the twelve degree-five corners on the [supplied chart](../geometry.py), rounded to nine decimal places. There are ten classes with 12 to 120 members. The fivefold centres and their first neighbours together occupy 72 of 642 sites. Class membership uses incidence and chart directions only.

* **External calibration.** Hold out a complete allocation. On the other three, estimate the class mean and population standard deviation of the contrast separately for active writes 1–32, 33–64 and 65–96. Give each allocation equal weight. Subtract that mean and divide by that spread on the held allocation. Every settlement covers the three bands. After write 96 freeze the last calibration. This is an extrapolation because the underlying fluctuations can grow. The first 12 windows have direct age coverage and the later 14 provide a sensitivity check.
* **Concurrent calibration.** Perform the same subtraction and division within each geometry class at each individual write of the tested history. This follows changes in spread without extrapolating. The tested corner contributes to its own reference. Strong signals can therefore be attenuated. No later write affects an earlier score.

For each variant run the [original detector](packet.py) again. Choose one of 46,224 moving paths and a fixed centre using only the first 16 writes of each window. Withhold the next 16 writes. Require all eight four-write blocks to exceed or equal one contrast unit, the later mean to beat the frozen endpoint, fixed centre and reversal, and the original ordering to rank in the top ten against 999 held-time permutations. The supplied bearings, speeds, active clocks, time boundaries, permutations and gates stay fixed. The selected paths can change. These are exploratory robustness checks on the same records. The three variants have no independent replication.

## Held decisions

Counts in the three individual test columns overlap. The last column requires the same candidate to pass all three.

| Calibration and ages | Windows | Fixed near fivefold | Localized | Beats three motion controls | Top ten order | All |
|---|---:|---:|---:|---:|---:|---:|
| Original, all | 26 | 25 | 7 | 0 | 1 | 0 |
| External, through 96 | 12 | 2 | 0 | 2 | 4 | 0 |
| External, later | 14 | 1 | 4 | 2 | 3 | 0 |
| External, all | 26 | 3 | 4 | 4 | 7 | 0 |
| Concurrent, through 96 | 12 | 1 | 2 | 3 | 2 | 0 |
| Concurrent, later | 14 | 0 | 3 | 2 | 3 | 0 |
| Concurrent, all | 26 | 1 | 5 | 5 | 5 | 0 |

Average contrasts on the later half of each window favour the fixed alternative in every variant. Compare columns within a row because the unit changes with the calibration.

| Calibration | Motion | Fixed | Frozen endpoint | Reverse | Shuffled |
|---|---:|---:|---:|---:|---:|
| Original | 1.184 | 3.258 | 2.428 | 2.639 | 1.143 |
| External | 0.902 | 1.507 | 1.530 | 1.303 | 0.802 |
| Concurrent | 0.927 | 1.476 | 1.521 | 1.281 | 0.845 |

One external path and three concurrent paths passed both localization and the motion comparison. Their shuffled ranks were 30 and 917, 289, 46 respectively. Two other external paths beat motion controls and ranked in the top ten, with weakest block contrasts 0.884 and 0.592. The time permutations break autocorrelations, so those ranks cannot be used as calibrated probabilities.

**Limit.** The original concentration is sensitive to class response. Similar gains, stiffness, resolution, background fluctuations or genuine signal concentrated at comparable sites can all be removed by this adjustment. The comparison does not identify which produced the effect. Neither success nor failure of this finite path test isolates a particle pole. Paths with other speeds, profiles or durations and excitations missed by the strongest training candidate remain unresolved.

## Replay

Use the folder containing the four unforced L3 allocation directories. The decoder regenerates matched.json. Tests verify agreement with the original paths, absence of the held allocation from the external fit, the frozen age rule and response to artificial class-dependent offsets and gains.

~~~sh
python3 -B -m model.candidate_laws.unison.round_screen.spectra.matched /path/to/natural
python3 -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison/round_screen/spectra/test_matched.py
~~~
