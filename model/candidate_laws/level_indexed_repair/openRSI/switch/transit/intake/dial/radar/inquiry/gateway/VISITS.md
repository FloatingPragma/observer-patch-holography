# A relay can predict the next return count

**2a and 2b · Level-indexed repair v0.1 · bounded Level 202 · seed 1486.** When 23 pays 10, can it predict how many working payments observer 40 will make between the two receipts surrounding this visit? In 40 classes of matching journal prefixes two answers occur. In every case **one more intake suffices**, with the prediction available at 23 before it sends the second payment to 40.

[Replay](visits.py) · [Preparation and records](../../../../../../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/visits/README.md) · [Wider comparison](../../../../../../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/README.md)

## What the two observers read

Observer 40 pays 23 once per working turn. At 23 each intake is a run of receipts. It includes this payment and possibly one from each of the two sides, 38 and 10. A **visit** means 23 pays 10. Select the last payment 23 made to 40 before the visit and the first it makes to 40 after the visit. At 40 match the receipts by payer and ordinal. Count the working issues between them. On the other arm 19 pays 8 and 8 visits 21. The two sides there are 3 and 21.

For example, suppose only 40 paid in the current intake and 23 used that one issue to visit 10. Its preceding payment to 40 was one intake earlier. Its next issue will use door 2. If the next intake includes any side payment, 23 can use door 0 too and pay 40 in that intake. The gap is **two**. If only 40 pays, door 0 waits one more intake. The gap is **three**. Seeing the first issue at door 2 closes the intake at 23 before any of these returns can leave.

## Finite implication

The replay checks three premises on the same eight journals.

1. One working payment of the sponsor reaches each intake in order. Each side pays at most once in that intake.
2. Each completed intake has as many outgoing issues as receipts. The doors cycle through 0 (sponsor), 1 (visit), 2 (other side). There is no extra grant to this relay.
3. A payment to the sponsor from intake $n$ is received after its $n$th working issue and before the next one, wherever both bounding issues exist. The replay checks this ordinal relation separately. It is a measured registration premise.

Let $C$ be the number of sides paying into the current intake. Index its issues from zero and let $j$ index the visit. There are $r=C-j$ issues left in this group. The previous payment to the sponsor was in this intake unless $j=0$, when it was in the preceding one. After door 1 come doors 2 and 0. If two issues remain the next return leaves now. If one remains it leaves in the next intake. If none remain it leaves in the next intake only when at least one side pays there. Thus the sponsor's count is

$$
[ j=0 ] + [ r<2 ] + [ r=0 \text{ and neither side pays at the next intake} ].
$$

Brackets count one for true and zero for false. Only the last term can require another reading. In that case count receipts before the first issue of the next group. This issue is at door 2. The replay checks that the last entry used by the forecast always precedes the issue to the sponsor. No global dating, elapsed time or assumed propagation speed enters the count.

## Tests and controls

| Records | Visit window by sponsor intake | Visits checked | Mismatches |
|---|---|---:|---:|
| 520 preparations including grants of 0, 1, 4, 5 or 6 to a side | 2–157 | 40,788 | 0 |
| 160 further five-grant preparations with prices on copies | 2–157 | 12,576 | 0 |
| 3,240 earlier exchange settings, both relays | 2–157 | 503,420 | 0 |

These are repeated comparisons within the same experiments. The first two panels give 480 and 160 distinct sets of eight signed words with no overlap between those two sets. The formula was developed using both panels. The wider comparison tests another menu of preparations. The [variable receipt comparison](README.md#can-the-receipts-move) also transfers to all 680 entries of the first two panels using the same alignment and bounds.

**Control.** The tempting rule $3-C$ misses 1,404 visits on the first panel and 200 on the second. Even a much longer prefix can be insufficient. On intakes 7–154 in the first panel hold fixed the relay, intake number, priority, starting sponsor, all starting doors, the relay's signed journal through the visit and the sponsor's signed journal through its preceding receipt. Among 14,092 classes, 40 classes covering 420 visits admit both two and three. This comparison hides side funding, reports and other journals. It does not exclude earlier forecasts on a narrower menu. The extra bit distinguishes the outstanding alternatives on these records.

**Calibration boundary.** Under a constant working period and a stable receipt position at the sponsor, a gap of $g$ counts spans $g$ local turns. With arbitrary receipt positions the count alone survives. The [fixed-date control](../../../../../../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/INTERVENTION.md#even-timing-all-arrivals-leaves-the-payment-delay-open) still admits different matched transfer durations. A relay's independently measured wait from a particular receipt to its reply would test that ambiguity.

Run `python3 -IBS visits.py` here.
