# Does moving the source change the spacing of repeated arrivals?

**2a and 2b · bounded Level 202 opening 1502.** Moving one of four grants from home 6 to home 1 changes which launch the far observer receives. The next two signals arrive at exactly the same spacing under both placements. The two observers match the issue to the arrival using the intervening receipts and each reads its own clock.

| Emitter → catcher | Successful launches, grant at 6 | Successful launches, grant at 1 | Credits between signals at emitter | Credits between signals at catcher |
|---|---|---|---:|---:|
| 47 → 9 | 60, 204, 348 | 39, 183, 327 | 55 | 1 |
| 9 → 47 | 142, 286, 430 | 139, 283, 427 | 55 | 1 |

For example, 47's successful launches at 1851, 1906 and 1961 reach 9 at 1931, 1932 and 1933 under placement 0. Moving the grant shifts the three successful launch credits at 47 to 1843, 1898 and 1953. Observer 9 reads the same three credits at arrival. The reverse comparison advances each successful launch by one credit at observer 9. The [bilateral tickets](readings.json) give both ends of all 24 successful flights, including the control.

**The finite prediction.** In the [144-shot survey](../README.md), 55 shots return to the emitter and one reaches the opposite catcher. Every interior door and the emitter's door return to their initial positions, each interior relay retains one unit, and receivers outside the chain keep what arrives. With the same mounting and sufficient grants, the same 144 itineraries repeat. Between corresponding launches one period apart the emitter therefore receives exactly 55 more credits. The catcher receives its single credit between corresponding arrivals. The grant relocation rotates the sequence by 21 or three shots, depending on the direction. Rotating a periodic sequence preserves its period. Three uninterrupted periods test that prediction with two distinct pairs per run.

**Change the observer's other receipts.** Between successive periods, a separately funded observer makes one whole turn outside the chain. Observer 18 sends one identified payment to 9, or observer 26 sends one to 47 in the reverse trial. The additional receipt falls between the distal detections in the catcher's own book. Every beam itinerary and every successful launch remains the same. Both successive intervals become **55 emitter credits and two catcher credits** in each direction and on either placement.

The ratio of the catcher's period to the emitter's period is therefore 1/55, or 2/55 with the extra local receipts. Written as detections per local credit relative to successful emissions per local credit, the inverse ratios are 55 and 55/2. The comparison of either ratio across the two source placements is exactly one, which also survives fixed multiplicative choices of units on the two clocks. A clock incremented only by the signal in this setup necessarily reports one credit between detections. The independent paid pulse makes that dependence observable. A gravitational redshift comparison still needs a source frequency and detector clock whose rates are independently calibrated on these same placements. This result establishes a source-dependent **phase** and a zero source contrast in this instrument's repeated **periods**.

## Replay

The [protocol and predictions](PLAN.md) were recorded before collecting the repeated windows. Eight native trials cover both directions, both grant placements and the control. Each acquisition starts from the same registered source preparation as the earlier survey, reserves 1,296 credits at the emitter, and makes 432 complete three-door turns in one continued bank. The control reserves six additional credits at the exterior pilot for two complete turns. The [compressed books](books.json.gz) contain every paid issue and receipt.

Run the acquisition in the simulator environment. The independent reader uses the standard library and checks every hop, every pilot receipt, and the full one-period reference itineraries against all three observed periods.

```sh
python -IB acquire.py
python3 -ISB read.py
```
