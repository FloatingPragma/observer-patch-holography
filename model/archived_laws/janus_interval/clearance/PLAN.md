# Is an extra observable necessary for a lossless changing delay?

A local follow-up to [Janus Interval](../README.md) using the existing request orientations. Janus is the reference candidate and the final law is open.

## 1 · Require a lossless comparison

Consider a finite contact that reads one disagreement bit per position. It reports either no delivery, an immediate delivery or a delivery held from the previous position. Both kinds of delivery count once. Require an immediate response at rest, reset under silence, no creation or loss of counts on finite inputs after flushing, and exact recovery of each input with at most a fixed finite delay even when the stream continues. Require some reachable condition in which both inputs give the same current output. Check whether a binary observable can suffice.

Use three conditions for a comparison instrument. From rest emit the current bit, entering a pause after an immediate delivery. From pause emit nothing. From a pending delivery always deliver. In the last two cases a one becomes pending for the next position and a zero returns to rest. Encode the three symbols by the alignment of the two reciprocal requests with their respective earlier signed directions. For immediate delivery both align. For silence neither aligns. For a held delivery only the endpoint which previously had a positive product aligns. Use the parity of deliveries for the angular response. The extra orientation is a supplied protocol.

## 2a · Blind reading of a contact

On both charts run all five-bit messages from 0, with position one the first possible reversal of a pole. Use empty and complemented empty openings. On 80 homes also use 0xEEEEE. In the listed order use seeds starting at 14830000, 14830100, 14830200, 14830300, 14830400 respectively. Add the integer value of the message with the first bit least significant. Within a panel reuse those draws for two extra matched checks on messages one and 31, at the base plus 40. Compare the observed symbol stream of each edge to the original disagreements obtained from endpoint records. Decode every input except the potentially censored last one without the original products. Require exact recovery.

## 2b · Can distant readers distinguish the same inputs?

Do not infer that a lossless contact is a lossless network. On 80 homes with empty opening the product records of home 16 and its neighbours should distinguish fewer than 32 messages. Adding the orientation of their requests should give all 32. The original source signs are hidden. The complemented preparation tests sensitivity to the sign convention. Keep the results on all three openings. The cases and the orientation convention were selected using the field equation. Test whether exterior observers at least three contacts away can distinguish a single pulse from five in matched full books. Keep failures even when every individual contact passes.
