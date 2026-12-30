# Can a neighbouring source forecast which way a free probe turns?

**Question 2b.** On Level 202, slice 1477, pay source 5 either 95 or 97 units, clear, and continue the archived buyer-9 measurement with one grant at 18 after that observer’s first receipt. Replay the previously measured one-unit flight from 0. On two fresh copies now release single units from 12 then 14, and from 14 then 12, clearing between releases. Every subsequent payment follows the ordinary law. Each traversed edge has a numbered payer and receiver. Use both service orders. The forecast below uses public comparison records at source budgets three higher, before the eight new single flights are taken.

## Prediction

| Initial budget | Donors in order | First flight, payments and terminal | Second flight, payments and terminal |
|---|---|---|---|
| 95 | 12, 14 | 17 to 201 | 17 to 317 |
| 95 | 14, 12 | 19 to 201 | 15 to 317 |
| 97 | 12, 14 | 40 to 188 | 47 to 237 |
| 97 | 14, 12 | 75 to 237 | 12 to 188 |

On budget 97 the free flight from **12** delivers 7→18→35→52 in both orders. No tested flight from 14 or on budget 95 delivers those three tickets. Across the shell between contact depths 2 and 3 around source 5, the two observers’ flights together cross outward/inward **2/0** on 95 and **8/6** on 97. Across depths 4/5 they give **4/2** and **7/5** respectively. Net crossings are two in all four comparisons. A station along a single flight also compares its incoming and outgoing contact-depth increments. On the flight from 12 when it goes first, their signed changes summed over depth-3 stations are **+2** on 95 and **−4** on 97. Sending 12 second gives zero on either budget. Every numbered edge, path and layer is frozen in [forecast.json](forecast.json).

## Why another source can calibrate this measurement

Source 5 has three distinct recipients, 0, 12 and 14, and starts occupied. Three extra grants suffice for three consecutive legal payments by 5, delivering one unit to each neighbour and restoring its ready door. Holding the source and original buyer-9/18 receipts fixed as preparations, abelian stabilization makes the total numbered transfers independent of the order in which available units are cleared. For each edge subtract the archived lower-budget source and weak run from the upper-budget source and weak run. Subtract the three direct payments by 5 and the actual lower-budget flight purchased at 0. The remaining directed counts must be those of the two new flights together. The archived grant at 18 in each weak run is triggered by its local receipt. Both triggers actually fired once. Reordering funding here is valid for total edge multiplicities; the forecast uses each run’s own recorded trigger.

Adding the two released units to this difference and balancing the endpoints identifies both newly filled homes. A cleared home can accept at most one extra unit. As long as one free unit moves, its next exit is the next surveyed door; it stops at the first still-vacant predicted endpoint. A second release can spend through the home the first filled. [forecast.py](forecast.py) orders the independent edge difference accordingly. This extends the particle pickup’s [adjacent-source calibration](../../../../../../../../../../../../../../particle_identification/energy/rest_pair/outlet_calibration/README.md) to individual flights with measured door changes.

Release order, service order, source contrast, the two closed cuts and the silent endpoint pair at 18/35 on 95 are controls. The source labels 95/97 give amounts previously measured at station 5 in payments minus receipts. Contact depth is the independently surveyed minimum number of links to 5. It supplies an integer range label for turning comparisons. Converting that label and those increments into metres, elapsed time, physical acceleration, rest mass or a galactic source profile requires a separate calibration.
