# Which unit paid the additional exit on the Level 202 flight?

When station 72 adds a unit, **the original pays the additional exit at station 2683**. The unit from 72 pays the same terminal ticket that the original paid when it travelled alone. All endpoints below come from the archived, bounded Level 202 grant-15 flight on seed 1499. Both trials begin after 72's door-2 payment, ordinal 581. At this shared cut the original is at 49, whose receipt is entry 3624, credit 1811. [Original preparation and local books](../matter_clock/TURN.md)

Filter the funded trial by each door’s last baseline ordinal. The surviving tickets trace one chronological chain in the joint books. Independently assign the granted units to those same tickets, admitting a late meter only at its recorded local debit. The last column gives every possible payer. [Reader](flight.py) · [Clocks and ticket-chain digests](flight.json)

| Baseline grants at the shared cut | Add one unit | Additional payments | Final issuer, door and ordinal | Local terminal clock | Units that can pay this ticket |
| --- | --- | ---: | --- | --- | --- |
| Original at 49 | 72 at the cut | 1,554 | 2683, 0, 151 | entry 901, credit 449 | Original at 49 |
| Original at 49 | 51 after entry 3481 | 1,551 | 2683, 0, 151 | entry 901, credit 449 | Meter at 51 |
| Original at 49 | 103 after entry 3329 | 1,573 | 2683, 0, 151 | entry 901, credit 449 | Original at 49 |
| Original at 49 and reference at 72 | 51 after entry 3483 | 142 | 330, 2, 238 | entry 1423, credit 710 | Meter at 51 or reference at 72 |
| Original at 49 and reference at 72 | 103 after entry 3331 | 124 | 330, 2, 238 | entry 1423, credit 710 | Reference at 72 |

The late meter at 51 or 103 waits for a named incoming ticket and its immediately following local debit. Each row compares the meter to its own withheld trial with the same baseline grants. [Meter preparation and checks](../flight_detection/README.md)

Station 72 spends its actual unit at entry 3484, credit 1740. Its first *above-baseline* debit comes at entry 3488, credit 1742. In between, a comparison balance waits where no actual surplus remains. The resulting chain ends at 2683; the unit from 72 pays ticket (6316, 0, 38). Even the order of two baseline tickets changes. Alone, the original delivers (103, 1, 556) then (51, 2, 581) to 72. Adding the reference reverses their order. An ordinal identifies a use of a door. The joint run supplies its own clocks, payloads and possible funders.

## Why the cut argument extends to delayed grants

Start at a common committed cut with prior transfers delivered, fixed outgoing stacks and neighbours, fixed eventual grant totals by site and full clearance to one resident per working station.

1. **The baseline fits.** At the first baseline debit that would exceed its station’s final joint debit count, all senders have consumed at most their corresponding joint stack prefixes. That station has received at most its joint final arrivals and funding, yet already paid its joint final debit count. Clearance leaves no surplus to spend. This contradiction proves debit-count monotonicity. Applying the same argument both ways for equal funding gives equal final counts.
2. **Every extra debit is funded in the filtered books.** The baseline quota equals initial surplus plus baseline grants and baseline receipts. Once that quota has been paid, each missing baseline arrival or pending baseline grant reduces actual available stock relative to the comparison balance. Thus an actual additional debit requires enough *already admitted* extra grants and *already delivered* above-baseline receipts. [Local arithmetic proved in Lean](CausalCurrent.lean)
3. **One extra unit forces one route.** Matching issue and receipt preserves its comparison balance. After admission, every causally closed cut has that balance at one station, on one ticket, or collected. The successive retained payments therefore follow the unused local stack entries in the same order as a single grant after baseline clearance. This claim concerns door ordinals and their order along the chain. Elapsed time, source payloads or energy along that chain still need measurements. If the intervention cancels or relocates a future baseline grant, the comparison needs a new accounting.

Run `python3 -B flight.py` here to verify the five comparisons.
