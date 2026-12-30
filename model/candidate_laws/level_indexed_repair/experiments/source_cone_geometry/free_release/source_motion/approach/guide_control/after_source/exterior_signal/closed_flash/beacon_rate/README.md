# Does the source flash change the rate at which a distant beacon is heard?

E sends 40 separate probes. It releases each one after counting 12 or 16 more marks on its own instrument. A distant receiver, V, keeps its own instrument running through the whole train. V hears releases **2, 17, 28 and 39**, all through door 2. The other 36 reach different collectors. The first pair of arrivals spans **one extra V mark** after the source flash. The next two pairs span exactly the same number of V marks in the flashed and stopped preparations.

| Releases received by V | E marks between issues | V marks, closed flash | V marks, stopped flash |
|---|---:|---:|---:|
| 2 → 17 | 180 | 181 | 180 |
| 17 → 28 | 132 | 131 | 131 |
| 28 → 39 | 132 | 135 | 135 |
| 2 → 17, wider release spacing | 240 | 241 | 240 |
| 17 → 28, wider release spacing | 176 | 175 | 175 |
| 28 → 39, wider release spacing | 176 | 179 | 179 |

At the 12-mark spacing, E sends the four identified probes after marks 15, 195, 327 and 459. V hears them after marks 17, 198, 329 and 464 in the flashed case, and 17, 197, 328 and 463 in the stopped case. A one-mark difference in absolute notebook position persists through the final detection. Its contribution to each of the two later *interval differences* is zero. Starting the beacon four E marks later shifts all eight endpoint readings by four without changing any span.

**Follow the same route twice.** In the flashed history, releases 2 and 28 take exactly E→R→B→V. E and V each count **312 marks** between these repeated transfers, or **416** at the wider spacing. In the stopped history, releases 2 and 17 take exactly E→R→C→R→B→V. E and V each count **180 marks**, or **240** at the wider spacing. The source circuit changes the first two paths in the train. The following 38 paths match between histories, as anticipated by the closed-flash insertion result. Their lengths can still differ from release to release. The four detections in the flashed history required respectively 3, 5, 3 and 9 ordinary transfers. [Predictions before capture](PLAN.md) · [Previous passive screen](../README.md)

## What the marks can resolve

These are exact counts of observer receipts. Each issue or science click is bracketed by successive local marks. Expressing time in uniform periods of its own pilot places a span of a measured marks within a−1 to a+1 periods. For an E span a and V span b, the possible continuous receiver-to-emitter ratio therefore lies between (b−1)/(a+1) and (b+1)/(a−1). For the first 180-mark interval those bounds are 180/181 to 182/179 after the flash, and 179/181 to 181/179 after the stopped control. The ranges overlap. The counts supply neither a physical value for a pilot period nor a proof of equal travel time on different paths.

A single constant travel delay and fixed relative clock rate would have to fit **every** pair of detections, even if both clock origins were free. At the 12-mark spacing, 28→39 would require a gain of at least 134/133. The 2→28 comparison bounds it above by 313/311 after the flash or 312/311 after the stopped control. Both upper bounds are too small. At the 16-mark spacing the incompatible limits are 178/177 and, respectively, 417/415 or 416/415. This excludes that joint clock-and-delay model for this guide. It leaves a comparison with calibrated propagation on the individual recorded routes as the next physical premise of OW-27.

E is …788051, V is …788056. Motor 12 pays E, and …788045 pays V. Every motor payment is retired on arrival. The unchanged near screen collects each separate science probe on first receipt. A probe reaching motor 12 is collected there before it can become further clock work. The source and comparison home both bid one unit before and after the train. In the dark control both pilots continue while no beacon issues or science receipts appear. On both Level 202 collars, 14 and 18, the independent reader pairs every transfer and reproduces the first 18 routes of the earlier unclocked instrument. This experiment measures a transient in local recorded intervals. Its interpretation as gravitational frequency shift would require independently calibrated clocks and propagation.

Run `python3 -IBS read.py` to check the [signed books](books.json.gz), or `python3 -IB acquire.py` to reproduce them in the reference simulator environment.

In a [held timing intervention](pause/README.md), waiting 97 extra E marks adds 97 V marks to the arrival interval containing the wait. Moving a 53-mark wait to a different interval adds 53 there, with the same source and route controls.
