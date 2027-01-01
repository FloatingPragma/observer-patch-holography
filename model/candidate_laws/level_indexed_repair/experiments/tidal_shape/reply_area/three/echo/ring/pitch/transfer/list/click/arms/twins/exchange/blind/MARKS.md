# What can 23 tell before the joint reading?

**2a · Bounded Level 202, seed 1486.** The [joint reading](README.md) is the first difference in the relay's retained journal with 19 and 40 registered. The relay has already received information about the placement. A different registration makes that information readable earlier.

[Reader and native check](marks.py) · [Signed books](books.json.gz)

| Comparison at 23 before intake $n$ | Placements distinguishable |
|---|---:|
| Retained signed journal with 19 and 40 registered | 0 of 40 |
| Largest carried marks after each completed intake | 0 of 40 |
| Largest carried marks after each individual payment | 20 of 40 |
| Incoming marks before merging | 40 of 40 |
| Register 23 with 38 instead, read the first direct payment | 40 of 40 |

**One example.** Start 40 first at opening 00020101. At intake 7, entry 14, a payment from 38 carries the latest known receipt count at 19. This is 1 for the single at 21 and 0 for the single at 38. If 10 pays first, its mark masks this difference when the relay takes the maximum. The decision intake at $m=23$ is 34.

**What stays in the book.** The kernel reads both marks on every payment and stores their componentwise maxima. Only the registered readers write a foreign mark to their receipt journals. With 19 and 40 registered, 23 retains the payer, contact identity, receipt count and labels. It keeps neither the separate incoming marks nor a history of their maxima. The native service can pause after a completed half-service. The intermediate values in the table come from following matched payments in order. They are information available on the incoming transfer. The archived journal omits those values.

**A direct test.** Register 23 with 38 on a copy. At the first payment from 38, 23 reads **3** if 21 held the unit and **2** if 38 did. Those are exactly the receipt counts in 38's book at that issue. The first issue at 38 goes to the collector and its second to 23. To make both payments and keep one resident unit, 38 needs three receipts when empty or two with the initial unit. In every tested case its count at the second issue equals that minimum. This is a different mark from the earlier 1 versus 0, which referred to 19. The first direct payment falls in intake 5, 6 or 7, before any of the test grants. On the reflected arm, register 8 with 3. Three identifies 10 and two identifies 3. Registering the two relays with each other instead reveals an early difference in half the comparisons.

Run `python3 -IBS marks.py` to reconstruct the comparisons. With simulator dependencies `python3 -IB marks.py --native` checks 12 intakes on three registrations in both service traversals. These prefixes match the eight signed books on all 240 archived trials. The registration changes which comparisons are recorded. Earlier access to the placement limits any inference about hidden phase from the later joint reading.
