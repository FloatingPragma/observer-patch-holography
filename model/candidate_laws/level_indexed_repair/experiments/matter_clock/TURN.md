# Which unit did station 72’s cycle tally follow?

Station 72 recorded credits **1741 and 1742** both when the original unit returned twice and when it never returned. In the second experiment, a separately funded reference made both visits. The complete working tickets identify which source supplied each terminal debit. This tests a proposed material-clock detector for OW-03.

## Three releases of the service hand

Start at the [same trial and same bounded patch](README.md#what-the-neighbours-recorded). During grant 15, the original visits 72 at credits 1740, 1741 and 1742. Each receipt has a single eligible unit. The following local entry pays it onward. The incoming and outgoing contacts are distinct readings.

| Credit | Incoming payer and ticket (payer, door, ordinal) | 72's incoming entry | Outgoing door → payee | Outgoing ticket ordinal | 72's outgoing entry |
| ---: | --- | ---: | --- | ---: | ---: |
| 1740 | (49, 0, 605) | 3482 | 2 → 49 | 581 | 3483 |
| 1741 | (103, 1, 556) | 3484 | 0 → 51 | 582 | 3485 |
| 1742 | (51, 2, 581) | 3486 | 1 → 103 | 582 | 3487 |

The three debits exhaust one complete turn of the hand. Between the first and third *receipt entries* only two debits have occurred. Each unit forwarded advances the local hand by one position modulo three. For a cleared, unfunded detector following a single unit, there is exactly one debit between consecutive receipts. Thus the hand at the next receipt is fixed by the previous hand and the receipt count. On isolated release 12 at the same station, exactly the same incoming slots, outgoing doors and masks occurred on credits 1737, 1738 and 1739. Both six-entry records read `fd fa fb f8 fc f9`. This sequence supplies no independent count of the original’s unwrapped phase.

## Add one reference after the identified original leaves

Repeat the stock-four, seed-1499 preparation, with the mounted reversed receiver priority, six preparatory grants, fourteen cleared releases at 0 and the fifteenth original. Stop on a locally specified ticket: 72 has just paid door 2, ordinal 581; 49 has received it at its own credit 1811, entry 3624. Both arms share all 581 transfers from release through this receipt. No surplus remains at 72. Fork this committed service cut and continue to clearance in each arm with the same scheduler parity, queue ordering, doors and histories.

| After the shared cut | Extra grant withheld | One ordinary grant at 72 |
| --- | --- | --- |
| New issue at 72 before its next receipt | None | At credit 1740, entry 3484, 72 pays 51 on door 0, ordinal 582 |
| 72 receives at 1741 | From 103 on door 1, ordinal 556. Original. | From 51 on door 2, ordinal 581. Reference. |
| 72 receives at 1742 | From 51 on door 2, ordinal 581. Original. | From 103 on door 1, ordinal 556. Reference. |
| 72 receives at 1743 | None before clearance | From 49 on door 0, ordinal 606. Reference. |
| Issuer of original’s terminal ticket | 6316, door 0, ordinal 38 after 2,202 more transfers | 2683, door 0, ordinal 151 after 1,569 more transfers |
| Issuer of reference’s terminal ticket | No reference | 6316, door 0, ordinal 38 after 2,187 transfers |

The consecutive receipt counts survive. The two incoming tickets arrive in opposite order and change source. Even the terminal ticket (6316, 0, 38) changes source. Station 72 can tell the preparations apart from its extra debit at 1740 and the order of its next two arrivals. The original and reference are both identifiable in the changed preparation, but the original provides no second or third sample at 72. No phase advance for that original can be assigned to the reference's visits.

**How identity was checked.** The cut has one available original at 49. The intervention admits one new unit at 72. At every continued working debit, the local records show exactly one eligible unit. Its outgoing ticket matches a receipt at the named neighbour on side, ordinal and mask. Both funded trajectories reach collection. Start instead at the two terminal debits and step back through their uniquely funding local predecessors. The paths lead back to the distinct opening units at 49 and 72. Their working tickets are disjoint and together exhaust all 3,756 issues in the funded continuation. Receiver priority is part of the native service and was held fixed. This identification would stop at ambiguous joint funding.

## Reproduction

The default reader verifies the archive and the two lineages in each direction, the control with the grant withheld and the five player frames. The native repetition rebuilds the cold bank, replays the shared cut and both arms, and compares every local book with the deposited acquisition. It requires NumPy and the C build used by the [public service](../../service.c).

```sh
python3 -I -B turn.py
python3 -I -B turn.py --reacquire
```

[Acquisition and verifier](turn.py) · [Shared prefix and two native suffixes](turn-books.json.gz) · [Exact readings and terminal tickets](turn-readings.json) · [Player frames](turn-replay.json)

[Replay this comparison in the Collider](https://ldc.floatingpragma.ai/?view=openwave&experiment=turn-tally)
