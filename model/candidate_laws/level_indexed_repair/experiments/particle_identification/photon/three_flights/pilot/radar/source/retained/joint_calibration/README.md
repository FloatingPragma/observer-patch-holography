# One clock comparison for a timed signal and a released unit

**On these bounded Level 202 preparations a local receipt resolves a one-mark ambiguity.** The measured round trip at 160 predicts the closing date of a separately released unit in **96 of 96** marked trials. An independently purchased length along its route also predicts every held date to the nearest mark. A count of contacts does just as well. This gives a transfer between instruments on a prepared guide. It leaves the interpretation as physical distance open.

## What the observers compare

Use the [same 16 settled preparations](../README.md), four guide settings crossed with two independent choices. Has there been a previous passage through 1940? Does 1603 hold a unit? A separate one-grant bid at 1940 identifies the next guide. The cost of the next payment at 1603 identifies the holding. Neither assay is applied to the travelling unit.

* In the existing optical exposure, 160 issues a tagged question and records the return door and its elapsed time T in 167 pilot periods.
* On a matched opening, 1947 passes **one** payment from 1930 at its receipt number k (2 or 5). The unit proceeds by ordinary service. Observer 160 records the first incoming door other than 167 and dates that arrival by the closing 167 pilot receipt d. The counts begin locally when each apparatus starts.
* In the follow-up, 1930 records whether a payment from 1935 precedes its first payment to 1947. Set f to one if it does, zero otherwise. This comparison uses only 1930's entry order. Read the three books together to predict **d = k + T − 15 + f**. The subtraction of 15 is a calibration on the short vacant arm. The two launches differ and their origins are apparatus settings. The expression d − k − f is a transferred date difference, with no independently calibrated one-way time.

| Incoming door | Paid contacts from 1947 to 160 | Optical T | d − k − f | d for k = 2, f = 0 or 1 |
|---|---:|---:|---:|---:|
| 417 | 17 | 23 | 8 | 10 or 11 |
| 417 | 19 | 24 | 9 | 11 or 12 |
| 417 | 23 | 26 | 11 | 13 or 14 |
| 417 | 25 | 27 | 12 | 14 or 15 |
| 1601 | 17 | 23 | 8 | 10 or 11 |

**Why the correction matters.** The [initial test](PLAN.md) with a single constant offset missed 16 of 32 dates by one. All misses came on one door. In the [follow-up](PHASE.md), the extra receipt left the original 32 dates and books unchanged after removal of the marker payments. To separate door from clock start, first buy a complete retired turn at 167 or at 1930, let it clear, then run the experiment. The first choice gave f = 0 on both doors, the second f = 1 on both. All 64 crossed dates followed the prediction. This is a new comparison on the same finite preparations. The original mismatch informed the choice of test.

**Disturbance controls.** Both pilots buy complete three-door turns. The apparatus collects their payments at delivery except for the one admitted at 1947. The receiver pilot ends on its first new intake or exhausts its budget. The reader pairs each pilot payment with its specific receipt, even where the later flight uses that same lane. Removing those pairs leaves the original [unclocked books](../flight.json.gz) byte for byte through clearance on every release. The controls with no admission leave no flight. With only six receiver marks all 16 arrivals still occur and none can be dated. A later science payment from 167 cannot finish that clock. Pilot funding, collection and start control are supplied instruments. Ordinary service determines the flight.

## Which distances predict a date?

Use the independent 1940 bid to choose the enrolled route before reading the flight. In 640 separate purchases on copies, give q grants to one station u and count the new payments by v as N(u,v). For each pair take the square root of

    [N(u,u) + N(v,v) − N(u,v) − N(v,u)] / (3q).

This is the [work ruler](../../../../../../../../common_readings/README.md). Compare its sum over the travelled legs to the single distance purchased between 1947 and 160. Fit a line from each candidate length to the date difference on just the 17- and 25-contact vacant arms at k = 2. Both have f = 0. Test the other 14 preparations once each. The launch shift tests the clocks separately.

| Predictor | Hits before correction | Hits after correction | Largest absolute corrected error in marks |
|---|---:|---:|---:|
| Path sum, q = 48 | 6/14 | 14/14 | 0.023804 |
| Path sum, q = 96 | 6/14 | 14/14 | 0.014428 |
| Endpoint, q = 48 | 5/14 | 1/14 | 5.339706 |
| Endpoint, q = 96 | Same value for both anchors | No affine calibration | — |
| Paid contact count | 6/14 | 14/14 | 0 |

Hits require an error below half a mark. Errors are rounded up and refer to the integer readout. At q = 96 the anchor path sums are 13.818587 and 20.333466 work units. Both endpoint distances are 1.262438. Different detours between the same endpoints can have different travel times. On these guides a count of N contacts gives exactly (N − 1)/2 for d − k − f. To distinguish the rulers, change the work sum enough at fixed contact count to predict different marks, or resolve a smaller timing difference independently.

## What the source measurement adds

At each guide setting and launch mark, give the four preparations equal weight. The first door and date distinguish earlier passage through 1940 (one bit) and give zero bits about the holding at 1603. The paired paths agree up to their first arrival at 1603. Whether 1603 then pays a neighbour or catches the unit identifies the independently priced holding. Joining that contact response to the first reading gives two bits in this ensemble. The second bit becomes available from the source's record. Observer 160 has no such information in its first arrival alone.

This comparison resolves a clock effect at fixed source and a source effect at contact. No extra pre-contact delay from the retained unit is resolved. Inferring gravity requires identifying physical stress and the fixed-volume entropy and area response on the same domain, or an independently predicted exterior motion and timing signal. The two bits measure distinctions under chosen weights. The flight lacks a species measurement, and the optical guide has no established invariant propagation speed. No Planck duration, late population or particle spectrum was assumed.

Run `python3 -IBS read.py` to check the [initial books and purchases](books.json.gz), [crossed clock starts](phase.json.gz) and the parent records. In the model environment run `python -IB acquire.py` and `python -IB acquire.py --phase`. Both check collars 12 and 13, wide enough to contain the work surveys. The shared preparation also reproduces the four original parent archives at their original widths.
