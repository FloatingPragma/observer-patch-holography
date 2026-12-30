# How much of a return trip is spent at the relays?

Observer 1950 releases a labelled signal between its second and third receipts from 1945. It returns via 189 between receipts 26 and 27. With a common pilot period and a transferable offset for each receiver and payer, **more than 4.06 pilot periods, or 17.66% of the elapsed time, must pass between receipt and onward issue at relays**. If each receiver’s offset can change with the launch, **0.47 period in total** fits the same notebooks. The difference matters when using a round trip to set a speed or range. [Original labels and quiet control](../README.md) · [Exact reader](relay_share.py)

### One local check

417 counts payments from 422. Its neighbour 160 counts payments from 1601. Compare their 14th receipts and call the date at 160 minus the date at 417 Δ. A transferable relative phase makes Δ the same on both launches. Each launch can have its own origin.

| Guide | What 417 and 160 record | Consequence in pilot periods |
|---|---|---|
| Negative 4/1/1603 | 417 issues after its 14th pilot mark. 160 receives before its 14th. | Δ exceeds the travel time on this contact. |
| Negative 4/2/189 | 417 receives before its 13th mark. 160 issues onward after its 14th. | The interval from that receipt to that issue exceeds 1 + Δ. |

In the second interval there are just two relay waits and the 417→160 transfer. Its purchased length is shorter than on the first guide by more than 0.00214 work-distance units. If travel time is a common positive multiple of those measured lengths, the two waits sum to **more than one period**. At least one exceeds half a period. This comparison leaves open which relay waited longer.

### A bound that travels to a different guide

Take a contiguous sequence of signal payments between two pilot receivers. Their last mark before the first issue and first mark after the last receipt enclose the whole sequence. The time spent in flight is at least the proposed conversion times the sum of the lower bounds on the purchased lengths. Every intervening wait is nonnegative.

Eleven such sequences form a closed comparison. The ending receiver and payer in each sequence are the starting receiver and payer in the next. Adding their inequalities cancels the unknown pilot offsets. The ordinal differences sum to **15 periods**, with more than **30.928 work-distance units** of flight. The reader uses the full rational length enclosures and obtains a conversion below **0.484986 period per work-distance unit**. A conversion of **0.4848** admits explicitly checked dates or strict interpolations for all 137,024 entries in the 16 guide books. This construction leaves individual relay waits free. It requires no fitted wait classes or agreement about the simulator’s execution time.

The positive 4/2/189 guide contributes **no segment** to that circuit. On this separate preparation 1950’s elapsed time exceeds 23 periods. With its independently purchased 48 lengths, total flight time is below 18.937 periods. The balance must be spent in the 47 internal waits. This is a retrospective implication on archived preparations. Allow the offsets to change, and a conversion of 0.60 with exactly 0.01 period at every relay fits all sixteen complete orders, including this one.

**Calibration still to measure.** Repeat the two marked openings with a separately funded timing comparison at 417 and 160. Measure the change in Δ while checking that the original guide receipts and controls survive the added reports. If Δ changes, its signed change enters the local inequality directly. 1950 already brackets the first difference between 0 and 23 periods and the second between −1 and 23 when all three pilots are uniform. The second pair of 14th marks can occur in either order. [Independent brackets and sharp bounds](MARK14.md) Phase transfer and the conversion of work distance to transit time remain premises. The result constrains clock and range calibration for OW-03, OW-29 and OW-30.

Run `python3 -IBS relay_share.py` in this directory. The exact certificate lists the eleven signed-guide segments with their endpoints and checks every complete book for both compatible calibrations. [Earlier transferable-phase and mean-wait tests](GUIDE_OFFSETS.md)

A [paid comparison at 160’s twelfth mark](MARK_REPORTS.md) now distinguishes the two offsets on the instrumented guides under equal uniform pilot periods. The two return paths also bound the sum of the two flight times without carrying either offset between launches.
