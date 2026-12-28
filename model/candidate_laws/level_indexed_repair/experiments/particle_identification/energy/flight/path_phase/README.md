# Which phase could the detour measure?

Observer 2603 read the same two phase coordinates after a flight of three payments and one of five. The extra two payments took the unit out and back on a single link. A phase that accumulates with every payment and a phase that reverses when the unit retraces an edge make different predictions here. The recorded phase belongs to the receiving instrument. A paid path supplies a way to discriminate proposed couplings once the instrument can read phase from the flight. [Flight and work controls](../README.md) · [Detector implementation](../measure.py)

## 2a · What did 2603 resolve?

On the bounded Level 202 preparation, the short path was 3108 → 3289 → 3110 → 2937. The detour inserted 3289 → 3472 → 3289. Capture enabled the same funded payment into 2766. On its own credits 1, 2 and 3, observer 2603 read the order of the payers that encoded a single bit. Across 144 fresh exposures it recovered the following signed converter words. [Flight books](../books.json.gz) · [Remote bits](../quadratures.json.gz)

| Flight and receiver dwell | Sine word | Cosine word |
| --- | ---: | ---: |
| Short, 4 | −3,906,502 | 7,423,474 |
| Detour, 4 | −3,906,502 | 7,423,474 |
| Short, 5 | −4,774,706 | 6,897,167 |

The supplied converter rounds each coordinate of a unit phasor times gain 8,388,607 to the nearest integer. Intersecting the two rounding bins with the unit circle gives an angular width of **1.34707817 × 10⁻⁷ rad or less** for the shared reading at dwell 4. An easy rigorous upper bound is 2/14,846,947 rad. In this quadrant the sine changes by at most one code divided by the gain, while its derivative throughout the interval is at least (7,423,474 − ½) divided by the gain. Changing only the receiver dwell gives a resolved shift between **−0.12110402 and −0.12110374 rad**, allowing rounding on both readings.

## 2b · Which paths would distinguish the hypotheses?

**A common phase per payment.** Suppose a future phase-sensitive detector faithfully reports a relative angle of 2θ for the two extra payments, with equal gain, offset and all other phase contributions fixed. To reproduce the existing readings this interpretation requires θ to be within **1/14,846,947 rad of an integer multiple of π**. This is a constraint on that interpretation. The actual converter starts its own bound mode on admission and reads its local dwell. The same records allow any phase on a travelling excitation that has no coupling to that converter.

There is an exact ambiguity even for a perfectly coherent detector. Each working transfer changes register lane. A path of length L from lane a to lane b therefore has L ≡ b − a (mod 2). Replacing θ by θ + π multiplies every path amplitude between those endpoints by the same sign (−1)ᴸ. It preserves every relative phase of such paths and every interference intensity formed solely from them. Longer routes or higher gain preserve this ambiguity. [Local transfer rule](../../../../../RULE.md) · [Finite parity proof](LaneParity.lean)

To read the sign in this particular per-payment convention, an odd-length signal could interfere at the receiver with a reference whose phase relative to the emitter was independently established across the two lanes. With a phase-locked balanced analyzer set to a bright fringe for θ, θ + π predicts a dark fringe. The reference, coherent preparation and coupling to the analyzer are open premises. Waiting at a station contributes zero paid edges. Using a hold to infer θ requires an independently established relation between phase per local dwell and phase per transfer.

**A reciprocal phase on each directed link.** If transport on the reverse of a link is the inverse of transport on that link, the measured out-and-back insertion cancels for *any* link phases. Even an ideal phase meter could place no bound on a loop phase from this detour. A separate prepared complete Level 202 trial already supplies a different path pair. Two three-payment arcs of the six-sided circuit meet at the same register, then use the same fourth payment. They enclose six distinct edges. Their length difference is zero, while their reciprocal phase difference can equal the phase around the loop. For example, a minus sign on one edge and unit factors elsewhere would reverse the ideal interference fringe here and leave the out-and-back test unchanged.

The junction actually retained bytes `0b 09` and `0d 09` for the two arcs. The outside reader saw `0b` on its first credit in both preparations. Enabling a marker on one arm gave `1b` and `0b` there, confirming sensitivity to a carried record. These were separate preparations. A loop-phase test still needs a coherent source, control of distinguishing records including the junction's, and a phase-sensitive joint readout. A frequency prediction for OW-03 or OW-30 additionally needs energy and clock calibrations on the same freely evolving excitation. [Measured arcs and spin comparison](../../../matter/spin/README.md)

On the same six-sided circuit a free return now gives an independent control. When the unit visits both clock stations, the downstream witness can read whether their two settings agree in all four preparations. Either first-pass path alone leaves two indistinguishable alternatives. Both returns pay the same task. [Native clock comparison](return_clocks/README.md)

Run `python3 -IBS check.py` here to match the two flight paths, decode the converter words, bound both angular differences and verify the arcs and marker control against the archived tickets. [Receipt reader](check.py)
