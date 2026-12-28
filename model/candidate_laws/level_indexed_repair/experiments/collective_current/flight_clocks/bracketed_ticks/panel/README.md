# Which observers can establish Ada's zero and three ticks?

**Nineteen journals suffice to match all three payments from 51 to 72 and prove how many receipts Ada recorded between them.** On the bounded Level 202 flight with the grant at 51 after entry 3483, observer 72 received those payments at credits 1744, 1747 and 1750. Ada had exactly three receipts on the entire enrolled interval, at credits 1954, 1955 and 1956. To establish zero between 72's first and second receipts and three between its second and third, the observers have to put the second receipt before Ada's first tick and the last tick before the third receipt. [Original preparation and clock records](../README.md)

## 2b · What the journals establish

The observers pool their compact journal suffixes from the specified common opening to clearance. Each book supplies its own complete entry order and the opening counters, neighbor list and priority needed to interpret its words. Across books, an issue and receipt establish precedence when their payer, payee, door, ordinal and payload match. A ticket to an observer outside the panel supplies only its enrolled endpoint. This comparison assigns no ordering to events at disconnected stations. It uses no transmitted clock marks, funding-lineage inference or scheduler timestamps.

| Which readings must be witnessed? | Minimum number of observers | How the panel changes |
| --- | ---: | --- |
| 72 identifies its three local receipts and Ada counts her own ticks | 18 | Pool the two chains below |
| Also match the three returns to their issues from 51 | 19 | Add 51 |
| Also match every Ada tick to its payer's issue | 21 | Add 5 and 7. The first payer, 3, is already present |

On the unique smallest panel for each reading, the first comparison follows **14 paid handoffs** from 72 to Ada. The second follows **12** back to 72. At every intermediate station the arriving ticket precedes the next departure in its own journal.

- From receipt 583 at 72 to Ada's first tick, the stations are **72 → 103 → 136 → 105 → 74 → 55 → 80 → 109 → 78 → 53 → 34 → 19 → 8 → 3 → 0**.
- From Ada's last tick to receipt 584 at 72, they are **0 → 3 → 8 → 19 → 6 → 17 → 32 → 55 → 74 → 105 → 136 → 103 → 72**.

The quartet **0, 34, 51 and 72** admits every nonnegative pair of interval counts whose sum is at most three, all ten possibilities including (0, 3) and (3, 0). Even pooling **every journal except 34's** leaves all ten possible. That larger roster does prove Ada's last tick preceded receipt 584. It loses the chain from receipt 583 to her first tick. Station 34 is necessary for this compact-ticket proof. A record at 34 distinguishing which preparation was used answers a different question from ordering these two clocks. The origin of the ticks at 49 is checked by the [separate funding proof](../witness.py).

## How the minimum was checked

For each of the two required comparisons, keep only events reachable from its start that can still reach its end. For each event in local-and-ticket order, take the union of the path lists from its preceding events, adding the event's own station to each path's roster. Discard a roster whenever a proper subset already reaches that event. Any continuation available to the larger roster extends the smaller one with the same future stations. This gives every inclusion-minimal roster at the endpoint. The first comparison has two and the second four. Taking the smallest union over the two lists, with the requested issuing stations enrolled, gives the table. Necessity follows because a finite partial order forces one event before another exactly when there is a directed path.

As an independent check, the reader discards unenrolled journals, rematches the remaining tickets from the compact words and tries every placement of 72's three receipts among Ada's three ticks. It rejects a placement when the proposed precedence would create a cycle. The 18-, 19- and 21-observer panels each admit only (0, 3). These minima concern this prepared flight and this method of pooling records. The released law supplies no elapsed time between incomparable records.

Run `python3 -IBS check.py` here. The certificate lists the local entry and ticket at each handoff, each minimum roster and every feasible pair in the controls. [Reader](check.py) · [Certificate](certificate.json)
