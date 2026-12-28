# Can station 23 time three returns with Ada’s and Bea’s clocks?

Station 23 can tell whether the extra grant travelled with the three background grants or after they cleared. It reads the ordinary clock marks from Ada (0) and Bea (11) on the first payment from 12. Those marks differ even though the three payments take exactly the same doors at exactly the same local readings in both runs. Pooling the books also reveals which tick increments the flight itself caused. [Preparation fixed before reading the marks](PLAN.md) · [Native records and all clock bounds](marks.json)

| Ticket from 12 on door 1 | 12’s issue credit | 23’s receipt credit | Ada / Bea on joint payment | Ada / Bea on serial payment |
| --- | ---: | ---: | --- | --- |
| 33 | 95 | 79 | 101 / 95 | 103 / 97 |
| 34 | 98 | 80 | 103 / 97 | 104 / 99 |
| 35 | 101 | 83 | 108 / 103 | 108 / 103 |

Every ordinary working payment relays the latest credit it has learned from each designated observer. At intake the receiver retains the greater of its own and the relayed mark for each observer. The table gives the marks actually sent by 12. In these six intakes they also equal the two marks known at 23 immediately after the named receipt. The clock marks are separate from the five source-label bits in the compact byte. The acquisition snapshots the sender’s native mark fields while its lane is issuing, then checks every mark independently against the matched compact words and opening marks. It checks every working book against the original reverse-priority seed-2713 exposures. [Local transfer of the two clock marks](../../../../service.c) · [Reader](measure.py)

## Which ticks existed without the flight?

With only the three ordinary grants and no grant at 12, Ada ticks from 101 to 105 and Bea from 96 to 100. Their four ordinary intake tickets, order and clock readings each reproduce exactly on both flight arms. In the serial exposure all eight ordinary ticks have already happened before the extra grant is released. Nonetheless 23 receives a more recent mark from each owner on ticket 34 than on 33. News of an earlier tick can take several payments to arrive. The direct positive control separately funds Ada and Bea with six units apiece. Through their common door they read changed remote marks in both directions, from 101 to 117 for Ada and from 97 to 112 for Bea. [Dark trial, clock origins and positive control](marks.json)

For the joint exposure, take the two target events at 23 and compare them with each actual intake at the clock owners. Count a tick as forced between them only if there is a chain of recorded local steps and matched payments from the first event to the tick and from the tick to the second. To find the full range compatible with the books, order each owner's measured ticks before, between or after the target pair and check whether the complete ordering remains acyclic.

| Two receipts at 23 | Ada’s ordinary ticks compatible with the order | Bea’s ordinary ticks compatible with the order | Excess-path ticks required at each owner |
| --- | ---: | ---: | ---: |
| 33 → 34 | 0–4 | 0–4 | 0, with none possible |
| 34 → 35 | 0–2 | 0–3 | Exactly 3 |

For the first interval, a single ordering of the agreed events places **all eight** ordinary ticks before ticket 33. A second ordering places **all eight between 33 and 34**. Both preserve the same joint books, their stamps and each matched payment. These alternatives concern the order that observers can establish. In the serial control the preparation procedure independently establishes that all ordinary inputs cleared before release.

There is a positive clock bound in the second interval. In both exposures tickets 33 and 34 reach 23 before Ada’s identified intake at credit 106 and Bea’s at 101. Ticket 35 already carries credits 108 and 103. All three intervening intakes at each owner are identified payments on the excess-current path. After receipt 35 there is no later intake at either owner causally reached from that receipt before collection. The records supply genuine remote clock increments and identify their source. An independent duration or material phase between returns remains open. A separately powered reference whose **own successive ticks** can be individually bracketed within the target intervals, and an independent calibration of transport delay, would distinguish a late report from time elapsed between the measurements. [Same-door recurrence](../RETURNS.md) · [Exact interval checks](measure.py)

The counts and bounds above are exact on this finite preparation. To reproduce all four native exposures, run `python3 -IB measure.py` here with the candidate's NumPy and C compiler dependencies. The test uses no half-service number as an observer clock.
