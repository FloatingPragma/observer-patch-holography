# Predicting an exterior probe from boundary receipts

Two preparations delivered **70 payments** across a 110-home boundary on the bounded Level 202 opening. Both had four grants inside. An observer outside the boundary counted where those payments arrived. Using just the counts per receiving home and the known exterior opening, the observers predicted where a fresh unit released at home 105 would go. In one preparation it paid **136**, which received it at its credit **1695**. In the other it paid **74**, which received it at **1819**. Both receipts occurred in new native runs. [Four fresh probe payments](probes.json)

## What crosses the boundary

Choose a fixed region and treat every outgoing payment from an exterior site back into the region as absorbed. The ordinary terminal collector also absorbs. Each exterior recipient counts the gross payments arriving **from** the region throughout the original clearing. Pool those counts by receiving home. There is no need to know the sender's identity within the region or when the payments arrived. Preserve the native exterior links, initial hands and stocks, and each exterior home's direct grants. Here every working site begins and ends with one resident unit and all direct grants are inside. The interior runs in the native experiment. The subsequent forecast computes with exterior homes alone.

The following table gives the two newly operated probe pairs. A register issues a real payment to its next door after clearance when given one fresh unit. Its clock counts only local receipts. A contact distance in the table counts working links from the closest interior home.

| Bounded Level 202 opening | Interior | Original four-grant settings | Gross boundary count in each | New funded probe | Predicted and measured first payment |
|---|---|---|---:|---|---|
| Seed 1499 | 12-home connected cut | 4 and 12 | 17 | 51, three contacts outside | 51 at credit 1732 pays 30, received at 1808. On the other arm 51 at 1733 pays 76, received at 1646. |
| Seed 1500 | 110-home contact ball | 0 and 8 | 70 | 105, two contacts outside | 105 at credit 1778 pays 136, received at 1695. On the other arm 105 at 1777 pays 74, received at 1819. |

The masks index the original four switches. The seed-1499 switch relocates one grant from home 6 to home 1, with the other three held. The seed-1500 pair makes the same relocation on its own background. Before operating the new probe we compared the forecasted tables for each pair, requiring the candidate probe's potential first payees both be exterior working homes and be different. Among the qualified probe sites we chose the one farthest from the interior, breaking ties by the lowest address. Three sites qualified on the 12-home cut and five on the 110-home cut. Selection uses the original boundary receipts and the supplied opening. It does not inspect any result from a newly released probe. [Selection and new native acquisition](probe.py)

## Why the exterior replay works

1. Keep the exterior issues in their original legal order. Make all external direct grants and all counted arrivals available at their individual recipient homes at the start. After any prefix the stock at each exterior site equals its original stock at that prefix plus the future grants and boundary arrivals advanced to it. Thus each original exterior issue remains legal. It pays through the same door because that site's cyclic hand has turned the same number of times.
2. At termination the advances have all been accounted for. The exterior stocks equal their original settled values. The projected issues give one complete legal execution of the exterior network from that pooled input. The candidate's least-action theorem fixes the number of issues at each register for every complete legal order. Its fixed cyclic doors then fix the number through each side, each final hand, and each outgoing ticket ordinal. The total arrivals at each home also fix its final native credit. The general proof applies when the projected execution stabilizes and the ordinary terminal and cut links are treated as absorbing. Moving the boundary payments to the beginning is a computation of totals and supplies no shared clock. [Paper theorem on counts](../../../../../../paper/executable_observer_construction.tex#L494) · [Lean complete-count theorem](../../../../../../Lean/ObserverPatchHolography/PayRule/Settlement.lean#L326)
3. There is a converse on this preparation. At an exterior home h, total expenses equal incoming payments plus direct grants, since its opening and final stocks agree. Sum the three predicted door counts at h and subtract the total arriving from other exterior payers and the direct grants at h. The result is the gross influx at h from the interior. Thus the recipient counts and complete exterior-issued door table determine one another on realizable preparations with this fixed opening. We checked this identity separately at every exterior home. A different opening-to-final stock increment would have to be added in the inverse formula.

The total net flux of the closed boundary, its gross count, and its vector of recipient counts are three distinct readings. The two positive experiments hold the first two fixed and change the last. At seed 1500, for example, boundary home 74 receives five versus four payments from the interior. During the original clearing 74 pays 105 three versus two times through door 0, with the additional paid ticket (74, 0, 608). The subsequent probe at 105 provides the independent check.

Two additional comparisons on the same seed-1500 ball test what the boundary data retain. In location settings 2 and 8 every individual crossing door has the same **signed net count**, yet 62 pays 91 through door 1 zero versus one time. Those arms have 62 versus 70 gross arrivals. Conversely, in settings 0 and 1 the **gross incoming counts at every recipient** and the entire exterior door-count table agree. Observer 188 nevertheless receives from 235 versus 151 at its own credit 1874. Thus even all signed door currents can miss a future-count difference, while the full gross input that fixes counts can still miss which payer arrives at a specified local clock tick. [Two checks against the original books](controls.py)

## How much was tested

The reader decodes the complete working-site books from six archived openings, verifies every boundary receipt against the issuing home, and uses only the receiving-home counts as input to the forecast. It checks the complete exterior issued-door table, all exterior credit increments and the inverse formula. To choose the cuts before looking at payments, take the eight source homes, their connected union of address-tied shortest paths from home 0, and the smallest contact ball about 0 containing all eight. The Level 0 enclosing ball covers the whole working network, so that cut has no exterior detector. The two other Level 0 cuts and all three cuts at Levels 3 and bounded 202 have exterior detectors.

The 192 original exposures contribute 477,792 exterior issues when counted across these overlapping cuts. On the 110-home Level 202 ball the location menu produced six distinct exterior tables at seed 1499 and three at seed 1500. Predictions also matched all 160 distinct archived fresh probe payments, which furnish 288 comparisons across eligible cuts. These counts describe exact deterministic replays. A small sample of independent cosmic observations would require its own statistical uncertainty. [Measured tables and controls](readings.json) · [Original source menu](../README.md)

## What remains for a gravity prediction

These measurements close a source-to-exterior comparison for **paid current and the first direction of a newly funded material probe**. The boundary arrivals are measured inputs accumulated over the clearing. An interior source law predicting those arrivals from enclosed ordinary mass, a physical clock and distance calibration, independent transverse area and proper volume, a freely released body with measured acceleration, and the ordinary gravitational coupling are separate requirements. Agreement of terminal door counts alone fixes neither arrival order nor carried pages, angular deflection in a metric or galaxy acceleration.

Replay the previously recorded exposures and the four new paid probes from this directory. The first two commands need standard Python. The third uses NumPy, a C compiler and the public v0.1 engine.

```sh
python3 -I -S -B check.py
python3 -I -S -B controls.py
python3 -I -B probe.py
```
