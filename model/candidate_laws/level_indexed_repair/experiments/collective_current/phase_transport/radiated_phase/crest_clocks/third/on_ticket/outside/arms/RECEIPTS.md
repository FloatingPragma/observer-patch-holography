# Which receipt ratios transfer?

**All three opening gaps agree in eight preparations. The proposed late multiplier misses on every new radius.** This is level-indexed repair v0.1 on bounded Level 202 trains. The final law remains open. [Prediction](INTAKE.md) · [Reader](receipt_ratio.py) · [Original panels](FLIGHT_PLAN.md)

## 2a · What the receivers count

Use the delayed three-crest launch at spacing two. Combine the two [flight panels](flights.json.gz) with the [nineteen books](../books.json.gz) for each trial, checking the overlap and omitting the four launch stations. The resulting 54 observers compare records together. F (62737) counts receipts from 63112. R (62742) and B (62832) count receipts from F. Each gap starts at the numbered receipt and ends at the next receipt on that contact.

| Radius | Windows | Opening 1 at F, R, B | Gap 14 at F, R, B |
| --- | ---: | --- | --- |
| 52, discovery | 2 | 4, 4, 4 | 6, 6, 4 |
| 48, 56, 60, transfer | 6 | 4, 4, 4 | 4, 4, 4 |

The numbers count signed passages through matched payments. In window 55 at radius 52 all three observers count 24 at gap 242. The late gap with [seventeen first deliveries](CEILING.md) has different endpoints. This table supplies no duration for it.

## 2b · From counts to durations

Date each payment at receipt. A forward passage starts at a receipt in an intake and ends when another observer receives one of the immediate issues that follow it. Assume positive durations repeat at fixed station, ordered intake and output lists and chosen positions, separately within each trial. The [closed walks](README.md) force every displayed interval to equal its count divided by four times F's opening gap. The calculation compares all three openings to one reference, allowing different clock origins. The transfer records had been used for earlier issue comparisons. Only the receipt test was held back.

For a strict example, date each receipt by four times its signed path count from its component root, plus its payer's position in the receiver's fixed priority list. A free origin for each connected component leaves repeated passage durations unchanged. The reader chooses origins to separate consecutive receipts and put each internal delivery strictly after the sender's previous receipt. Insert each intervening issue run in order just after that previous receipt and before all its destinations receive it. Leading issues can precede all receipts. This constructs dates on the enrolled books. It makes no claim about an external clock.

If response durations may drift, halve the slope of the date map over F's six-passage gap from 14 to 15 on the discovery trials, with slope one elsewhere and continuity at both ends. Every strict comparison survives. F's opening duration stays fixed and the later gap becomes three quarters of it. The original ratio therefore depends on repeatability. Even with that assumption, the ordinal 14 alone fails to predict it across openings.

Run `python -IBS receipt_ratio.py` from this folder. The [funded pilot](ACTIVE.md) uses a separate calibration.
