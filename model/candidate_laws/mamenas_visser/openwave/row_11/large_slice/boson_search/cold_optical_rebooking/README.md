# An extra gateway booking carries upstream phase into a cold receiver

On all six archived optical routes in both directions, a positive collector comparison followed by a positive comparison at the same gateway delivers two independent input amplitudes to a cold-source receiver. Opposite calibrated upstream phases give opposite signed receiver readings at identical accepted probabilities. The simultaneous 99% lower magnitude is 0.52756. Reversing the booking order or copying the upstream address removes the contrast. [Replay](__main__.py) · [Observer records](receipt.json.gz) · [Finite phase implication](ColdRebooking.lean)

## Use the same energy line and compare the booking order

At all sixteen held openings, reconstruct the original four preparation heralds on the six 10M routes, in both source directions. Verify 29,760 original comparison bits and 2,880 terminal bits. Use the same lower clock line as in the successive-aperture comparison. Separate source and receiver Ramsey banks calibrate it at about 0.88044 radians per reference booking. The source emission and first gateway give an unresolved amplitude pair at the source outlet and receiving relay. Use the actual retained comparison outputs in this experiment. Ordinary formation delivers separate material with turns selected by the posted signs. [Held preparations and clock references](../retained_momentum_aperture/README.md) · [Previous one-collector branch](../successive_optical_apertures/README.md)

After the first gateway, leave the source outlet coherent until the final cold herald. Offer the collector comparison between relay and pickup, then offer the original antipodal gateway a second time. The native signed comparison operations supply both bookings. Preserve the lower-line received event and read either the occupied receiver position or the signed phase between the relay and pickup. These are separate analyzer settings on copies with the same heralds, route and signed word. The two upstream phase challenges use one independently calibrated local turn or its inverse before the collector. Their rates agree for every complete four-sign word.

## The cold-source read keeps two inputs on one retained word

Write the upstream location amplitudes as $a,b$. Collector plus retains $(a,b/2,b/2)$ in the outlet, relay and pickup chart. Gateway plus then averages the first two entries. The final cold-source selection leaves

$$
(a,b)\longmapsto (a/2+b/4,\ b/2).
$$

The two input columns are independent, with determinant $1/4$. Gateway minus instead rejects the pickup component because both gateway ports have the same cold reference on that component. Collector minus rejects the source-side amplitude before the gateway is rebooked. The executable contracts the actual signs on the four-port material and checks every word of length zero, one and two on the two contacts. Collector plus followed by gateway plus is the only rank-two cold map among these 21 continuations, for every tested orientation. [Finite injectivity and phase identity](ColdRebooking.lean)

For a real two-location map, the imaginary interference term at the receiver is the input term multiplied by the map determinant before normalizing by accepted probability. The two opposite clock phases have identical accepted probabilities and identical receiver position probabilities even with the whole signed word retained. The signed-quadrature counts reverse on the rank-two branch. Both banks resolve the reversal for every earlier sign pair. All other final signed branches give intervals containing zero. Combining both final gateway signs retains a lower contrast of 0.43416 once the collector plus sign is kept. Copying the incoming location removes the relative phase. Reversing the two bookings compresses the received output back to one independent location direction. Both controls give zero signed response in the checked laws and intervals containing zero in the simulated banks.

The result establishes phase-preserving cold arrival under this selected native retained schedule, without an added material exchange. The two received directions here are relay and pickup amplitudes at one clock line. Their physical momentum and transverse field interpretation need independent measurements on this same receiver. The archived ordinary evolution supplies the geometry and preparations for this replay. [Retained clock-energy ledger](../retained_optical_arrival/README.md) · [Finite light-signal premises](../../../../../../../../Lean/Screen/LightSignalMaxwellComposition.lean)

Run from the research root.

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.boson_search.cold_optical_rebooking
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_11/large_slice/boson_search/cold_optical_rebooking/ColdRebooking.lean)
```
