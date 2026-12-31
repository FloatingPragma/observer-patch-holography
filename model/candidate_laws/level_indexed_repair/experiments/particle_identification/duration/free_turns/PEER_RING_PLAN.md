# Can we bound the short return at 215 without a controller?

Use level-indexed repair v0.1, bounded Level 202 q97, seed 1477. Work on the [same settled account](source_race.py) with supplied turns and the unit at 266. The [window test](PEER_ARC.md) used launch orders to bound V. Without those orders an extra delay on just five classes can make V arbitrarily large. We aim to test this freedom directly. The final law remains open.

## 1 · Release once

Pay for the [mounting](peer_ring.py), then give 131 and 133 one grant each before any service. Expect 168 to hear 131 and 133 in that order and pay 131 and 133. Keep all seven releases to settlement in both service orders. Compare the full local preparation and release histories. No grant follows any trigger.

## 2a · Hold out the first issue

One side returns through 131. Route A visits the clock at 215. Route B goes through 71 and 46. On AB and BA use the switch from 77 to 100 to take both routes. The guide returns through 133 and visits 18 additional contacts on its long setting. Contact counts suggest the test. They supply no elapsed times.

| Route | Setting u at 215 | Guide | Listener | Payers before its first issue |
|---|---:|---|---:|---|
| AA | 2 | short | 139 | 102, 106 |
| BB | absent | short | 73 | 48, 50 |
| AB | 2 | long | 73 | 48, 50 |
| BA | 2 | long | 139 | 102, 106 |
| AA11 | 11 | long | 139 | 102, 106 |
| early | 10 | long | 139 | 106 |
| late | 12 | long | 139 | 102 |

Expect 139 to pay 178 and 73 to pay 102. Check the opposite payer follows that payment in the last two controls.

## 2b · Compare durations from paired records

Start at the receipt at 168 from 131. End at the receipt of the listener's first payment. Take AA + AB + BA minus BB and twice AA11. Check that every description cancels on the guide, including the switch of listener. On the other side expect three copies of V minus two copies of \(R_{11}\) plus a sum H of 32 positive passages. Check these copies against the [sixteen junctions](PEER_ARC_REPEAT_PLAN.md). Under repeatable positive passage delays, \(R_{11}=V+9g\) would give \(V+H=18g\). This would give a finite upper limit independent of the window controller. It would leave the conversion to proper time open.
