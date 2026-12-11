# Can a field pulse create the charged stock from an empty preparation?

Two receivers at Level 202 offsets **1557806150** and **1557806151** compare their enclosed charge, sharp material load and the outward electric flux of their common seam. A circulation applied on a disjoint hexagon reaches them at the second field update. Across both pulse signs and the silent preparation, the empty endpoints return zero load and charge. Giving the second receiver the registered double instead produces one negative single on either endpoint with total probability one. Keeping the double and withholding repair gives zero single outcomes. [Collider acquisition](measure.mjs) · [Complete readings](readings.json)

## Source and controls

The aperture uses three adjoining hexagons from `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The deposited service at rank 49 identifies a vacancy opposite a double. The rank locates the original booking. The field drive, planted stocks, five field updates and endpoint assays are fresh preparations on this wiring. The native electric comparator and material kernel are pinned to Collider commit `137ed066329209f82bab318f26ec8f11eb942359`. [Deposited addresses, slots and port records](../../../row_30/collective-wiring.json)

On the empty preparation every material site is vacant. On the positive control the second receiver starts with a double of charge −3 thirds. Three separately parked colour singles each carry +1 third at offsets 1557806887, 1557806886 and 1557806169. The initial directed seam fields satisfy Gauss's law at each owner. Each of six observers on the driven hexagon adds the same signed flux to its forward seam. They check the reciprocal copies and sum their six forward readings. Before the field advances, the silent face sums are 0 thirds on the empty preparation and −9 thirds with the double. The applied field changes either sum by six times the added flux per seam. The field updater propagates this prepared classical pulse freely before a single booked material comparison. The index of an update specifies the sampling appointment.

| Added flux per forward seam (thirds) | Change in initial face sum (thirds) | Change at the first receiver after five updates (thirds) | Negative single at either end, empty | Negative single at either end, double supplied | Negative single at either end, repair withheld |
| ---: | ---: | ---: | ---: | ---: | ---: |
| −10000 | −60000 | +430000/19683 | 0 | 1 | 0 |
| 0 | 0 | 0 | 0 | 1 | 0 |
| +10000 | +60000 | −430000/19683 | 0 | 1 | 0 |

Each change subtracts the silent reading of its own material preparation. On the supplied-double trial the first receiver's silent reading is 24878/19683 thirds at the fifth update. The two endpoints record opposite oriented fluxes. With repair, all four stock, coin and signed-collar branches carry weight 1/4. The stocks have loads (1,1) and enclosed charges (−3,0) or (0,−3) in thirds. Without repair the same incident field leaves loads (0,2) and charges (0,−3). Reading charge alone at the second site would conflate the double with one of the daughter outcomes. The probabilities are exact squared native amplitudes. An independent exact-rational seam recurrence reproduces the pulse at all six sampled marks, including its initial zero and first arrival. [Independent tests](test_field_threshold.py)

## Domain of the vacuum result

On the seven native labels in order (vacancy, three colours, weak upper, weak lower, double), the weak counts are (0,0,0,0,1,1,2) and the colour counts are (0,1,1,1,0,0,0). The script checks both sums on every output term of all 49 input columns of repair, exchange and withhold. A pure field advance changes only seam and face readings. Starting with both sums zero on the complete aperture therefore leaves every site vacant on every output branch. Induction applies after every recorded outcome even when those outcomes choose the next operation, provided the controller supplies no material and the boundary admits no incoming stock. A conditional selection among branches of positive probability preserves this conclusion. A supplied double closes a different initial inventory and serves as the positive detector control.

These receivers resolve an incident field and a material source. Their vacuum response is independent of pulse amplitude throughout this sharp gate menu. It gives no finite light-to-matter threshold or rest mass. A detector of photon number, incident and outgoing photon energy, or mechanical recoil would establish other observables. [Calibrated radiation and its material controls](../../radiation_balance/README.md)

From the repository root, with the pinned Collider checkout supplied as `$COLLIDER`:

```sh
d=model/candidate_laws/reciprocal_seam/openwave/row_02/electron_weighing/field_threshold
node "$d/measure.mjs" "$COLLIDER" --verify
python -B "$d/test_field_threshold.py"
```
