# Which readings can share a constant clock rate?

O hears a pilot from K. Y hears a pilot from O. The histories allow a constant relation between those **selected** marks while the timing apparatus is powered. Keeping every incoming credit on both observers’ normal clocks reveals rate changes within the same run. This comparison permits each one-way payment to take a different amount of time.

| Calibration during powered operation | Allowed constant slope, O pilot units per Y pilot unit | Forecast tested |
|---|---|---|
| Original single-return family, ring | 10/9 < slope < 17/15 | 9/8 |
| Four-request series, funding 2,3,3 | 136/121 < slope < 98/87 | 9/8 |
| Four-request series, funding 2,2,2 | 142/95 < slope < 140/93 | 3/2 |

The last two intervals require one slope to work on both source holdings, both guides, both collar widths and the withheld and five-mark delayed-return controls. Each copy may have its own clock origin. The units follow the actual payment streams: over three K marks, eight grants at O feed a three-door turn on the first program. On the second program six grants feed that turn. The reader reconstructs a date for **every recorded issue and receipt** at each forecast slope. The forecasts lie in small but nonzero intervals. [Long series and controls](../README.md) · [Original source preparations](../../return_pilot/README.md) · [Plan](PLAN.md)

**Why all incoming credits give a different result.** On the vacant original ring, Y credits 50→54 span **more than three** O-credit units. Credits 21→50 span **less than sixteen**. A single rate would have to exceed 3/4 and lie below 16/29 in the same book. This is the funded 22nd-return run. On the occupied ring the 18th return gives incompatible limits of 3/5 and 8/15 in one book. Each individual longer exposure rejects an exactly constant conversion of the two full credit streams as well. These statements concern the observed traffic at this apparatus. They coexist with the [direct finite-window clock comparison](../README.md). Including Y’s pre-power preparation even excludes a fixed 9/8 slope for the occupied pilot stream. The calibration has a measured domain.

**How to recover the allowed interval.** Date O’s chosen receipts by consecutive integers. For each selected Y event j find the latest O credit in its causal past, Lⱼ, and the earliest O credit in its future, Uⱼ. Use the full historical notebooks, including ticket pairs across observers. Keep a missing endpoint unbounded. A constant-rate description assigns j the date a+bj. Every available lower endpoint must lie strictly below that date and every available upper endpoint strictly above it. Eliminating a gives a lower bound (Lⱼ−Uᵢ)/(j−i) and an upper bound (Uⱼ−Lᵢ)/(j−i) for each i<j whenever their respective endpoints exist. A missing bracket stays missing.

Conversely, at any positive slope strictly inside the intersection, the finitely many bounds on a leave an open interval. Assign dates to the selected receipts, then extend over the finite paid order: place each undated event just above its predecessors, using a step smaller than the smallest distinct fixed-date separation divided by the number of events plus one. The [reader](read.py) constructs and checks this extension at the forecast slopes. This proves compatibility with all collected tickets. The [finite Lean implications](Transfer.lean) check both the two-return duration bound and the necessary slope inequalities.

The measured transfer changes when the funding changes with the source held fixed. It calibrates this instrument in recorded marks. A gravitational frequency shift would require an independently justified link between each selected stream and the relevant observer frequency standard in its effective spacetime.

Run `python3 -IBS read.py`. From the RER Lean project run `lake env lean /path/to/Transfer.lean`.
