# An independent clock dates all three returns at station 1

Station 1 sent one free probe that went to 6 and back, then to 2 and back, then to 4 and back. A separately funded driver paid even when no probe was released. Station 1 received the three returns **between successive pilot marks 3–4, 4–5 and 5–6**. An independent driver on the other side of the apparatus reproduced all three dates. Delaying the launch by one received mark moved every return exactly one bin later.

| Probe event on station 1's own book | Released after mark 2 | Released after mark 3 |
|---|---:|---:|
| Issue to 6 | 2–3 | 3–4 |
| Return from 6, then issue to 2 | 3–4 | 4–5 |
| Return from 2, then issue to 4 | 4–5 | 5–6 |
| Return from 4 | 5–6 | 6–7 |

The entries in one cell keep their listed order; their dates within the bin remain free. All four complete-turn science exposures preserved the first seven paid transfers of the original uninstrumented probe, including its original six-transfer sequence through the last return. The no-probe controls supplied the same six or seven marks. Reversing the service enumeration reproduced the complete signed books in every preparation. [Registered protocol](PLAN.md) · [Observer records](books.json.gz)

### How does the clock stay out of the way?

Every neighbour of 1 is on one of those excursions. On the primary instrument, driver 13 pays a full turn and one payment reaches 4. That receipt, with two additional grants, allows relay 4 to make a full three-payment turn. Station 1 really receives one of the payments. The lab collects all three on arrival. The other driver payments are also collected on delivery. The three ordinary relay issues restore the prior paying door, preserve the working holdings of all receivers and preserve any separately released probe that arrived at 4. Driver 13 also receives the relay's payment back, so its own local book identifies each cycle. The replacement uses driver 17 and relay 6 with fresh copies of the same opening. The restored property concerns subsequent ordinary work; every laboratory receipt and issue stays in its observer's history.

On the relay-4 copy the science answer from 4 shares an inlet with the pilot. The two parties can distinguish them by matching the actual paid ordinals of the relay's purchased turns. On the relay-6 copy the answer from 4 and the pilot come through different local inlets. The complementary identification applies to the answer from 6. The driver funding, two-grant supplementation, immediate collection at each receiving end and the local trigger for release are declared apparatus. The book comparison does not assume a global clock or a fixed physical period for that apparatus.

### What time and range can jointly predict

Without any uniform-mark assumption the first and last returns enclose the complete interval between marks 4 and 5 on the mark-2 launch. The whole trip from the first issue to the last return encloses marks 3 through 5 and lies within marks 2 through 6. If the pilot marks have one repeatable physical period P, the three excursions and the intervening handling take **strictly between 2P and 4P**. Each individual excursion straddles one mark. Its uninterrupted reading on the probe-only apparatus was one incoming credit.

From the common original launch, the elapsed time to the last return must exceed **3/2** times the elapsed time to the first, under that uniform-period premise. Write the launch date as x periods after mark 2, with 0 < x < 1. The first return is strictly before mark 4 and the last strictly after mark 5, so the ratio exceeds (3 − x)/(2 − x). Meanwhile the 96-grant work-range ratio from 1 to 4 versus 1 to 6 is √(96/97), below one. The later return follows two previous excursions; these cumulative arrival dates cannot be used directly as the two spatial ranges.

A bound for the individual legs also follows. Suppose a common lower time price τ per unit of purchased range applies to all six transfers. Their elapsed time costs at least 2τ(r₁₆ + r₁₂ + r₁₄) and is less than 4P including all handling. At the 96-grant prices this requires τ/P < 2/(√(97/144) + √(65/96) + √(2/3)), approximately **0.81298 per work-range unit**. The 24-grant bound is 0.81659. The paid events constrain a proposed propagation calibration; the within-bin flight times, proper lengths and any universal signal speed require additional measurements. [Independent purchases](../../README.md) · [Underlying free returns](../README.md)

### When the pilot changes the probe

If 4 makes just one issue per driver receipt, each turn advances its door. In the registered six-stroke control, the first return arrives before the next pilot mark. A follow-up let the driver run for eighteen strokes. The third outbound science payment reached 4 and then went to **13**, removing the original third return to 1. The pilot itself delivered seven marks with the probe and six without it. This control distinguishes a funded stream that changes the measurement from the complete-turn instrument whose science prefix and mark count both survive. [Follow-up registration](SHORT.md) · [Longer control](extended.json.gz)

Run `python3 -IBS read.py` for the signed comparison, mark bins and range bounds. In the native environment run `python -IB acquire.py` and `python -IB acquire.py --extended` to replay both archives. [Acquisition](acquire.py) · [Receipt reader](read.py)
