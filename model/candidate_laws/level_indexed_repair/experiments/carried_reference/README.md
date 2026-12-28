# One clock bit identifies the source of an otherwise identical payment

Station 51 received from 72 at credit **1738**, entry **3478**. It immediately paid 72 back on its door 2, ticket **581**, entry **3479**. Its entire compact payment history through that debit is identical in two preparations. In the first it returned the original unit, in the second a reference unit launched at 72. **51 could distinguish them before paying.** Its last receipt carried mark **1700** from station 136 in the first preparation and **1697** in the second. One bit suffices for these alternatives: has the report of 136’s completed turn arrived?

This answers a detector question for OW-03. An external clock report distinguishes two tracked sources even when the payer’s own clock, receipts, transfers, ordinals and five-bit labels all agree. A self-starting, frequency-rigid phase of freely moving matter remains open. [Registered forecast and placement control](PLAN.md) · [Five replay frames](replay.json)

## What was received, and by whom?

Use the two arms of [the station-72 turn experiment](../matter_clock/TURN.md). Both start from the same bounded Level 202, seed-1499 preparation with fourteen cleared launches and the fifteenth original unit released at 0. After 581 common transfers, 72 has just paid the original to 49. Either withhold extra funding or admit one unit at 72. The original and the reference remain identifiable through collection by matching each debit and its unique funding receipt, also in reverse. The classification below sees only the incoming report. The independently reconstructed lineages score its answer.

136’s calibration issues occur on its credits 1697 through 1700. It pays 177, 105, 103 and 177 through doors 2, 0, 1 and 2. Its side-2 ordinal increases from 567 to 568. This certifies one completed service turn. The source has exactly those four outgoing tickets, credits and entries in both arms. Only the units funding them change. With the extra grant, 136’s visits at 1698 and 1700 come from the original, while the visit at 1699 comes from the reference.

| 72's receipt count | Incoming payer in the withheld arm | Mark of 136 | Incoming payer in the extra-grant arm | Mark of 136 |
| ---: | --- | ---: | --- | ---: |
| 1740 | 49, ticket 605, original | 1697 | 49, ticket 605, original | 1697 |
| 1741 | 103, ticket 556, original | **1700** | 51, ticket 581, reference | **1697** |
| 1742 | 51, ticket 581, original | **1700** | 103, ticket 556, reference | **1699** |

At 51, every compact entry before the funding cut is common. From the cut at entry 3477 through the payment at 3479 both books read `fc fa`: receive the same signed contact from 72, then pay it back. Both bytes carry mask 31. No grant occurs at 51. Every decoder using only that compact book and its local receipt date must give the same answer in the two arms. A decoder that also checks whether the delivered mark has reached 1700 separates them. Its successful reading at 51 uses one fixed reader placement and one common working ticket. A second payer, 103, also pays 72 on the identical local credit, entry and ticket across arms, but its earlier compact entries differ.

## Which observer can read a report of 136?

Every native working transfer carries the greatest known clock mark of each designated reader. The receiver takes the maximum with its earlier mark. A named reader keeps that value at each receipt. An outgoing debit between receipts spends stock and turns the hand; it cannot advance a foreign clock mark. The [native service](../../service.c) implements these rules and the [local journal](../../engine.py) exposes the saved named-reader marks.

136 and 72 lie in the same lane. The standard two-reader instrument requires opposite lanes. Designate physical 136 and 51 for the matched-ticket result. 51’s own journal gives the mark at entry 3478, before it pays. Separate placements at 136+49 and 136+103 reconstruct the other marked deliveries. Each reindexing preserves the physical addresses, lane, doors, receiver priority, funding and initial conditions. Reacquisition checks the whole common flight prefix and both complete continuations against the original compact books in every placement. The foreign mark of 136 propagates independently of the second named reader, which licenses comparison across these reproducible preparations.

At the first visit, 49 receives the original straight back from 72. The returning maximum at 49 agrees with the mark 49 just sent. This determines 72’s initial retained mark. At its next two visits take the maximum of the preceding retained value and the incoming report in the table. The retained and incoming values agree in both arms. These are causal reconstructions of what reached 72 from its payers’ own recorded marks. The ordinary, unnamed 72 compact notebook records incoming slots and masks only. The two-source decision at 51 needs neither a reconstructed 72 clock field nor access to the other preparation at decision time.

**Placement control.** Designate physical 0 in place of 136 and repeat the same three legal payer placements. At all three matched receipts in both arms the delivered mark is **1953**. Even the full three-number sequence from this clock cannot identify the unit. On the two registrations above the 136 bit separates four scored returns. These come from two prepared histories. The two raw 72 credit numbers coincide across arms, but its full notebook distinguishes the arms by an extra debit and reversed incoming tickets. The equality of complete compact records is the stronger, separate result at 51.

136’s turn records interactions at a particular external station. A report can wait in a station and then be copied onto another unit. The completed turn at 136 also occurred on the driven bank, although its report had not reached 51 on the tested return. No time is inferred from payment indices, and the report does not establish a portable material frequency, a new species or an energy scale.

## Reproduce the result

With Python 3 run the first command to check the saved reports and independently verified lineages. The second rebuilds all six placements with NumPy and the public C kernel, checks the complete matched books and compares both arms’ dated reports against the archive. Each placement uses the same original opening. The native acquisition records the training source, two payer-side entries and the matched entry at 72 for every sampled return.

```sh
python3 -I -B check.py
python3 -I -B acquire.py
```

[Acquisition](acquire.py) · [Named observers’ dated reports](reports.json) · [Reader and scorer](check.py) · [Matched tickets and controls](readings.json)
