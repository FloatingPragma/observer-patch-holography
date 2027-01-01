# How early can X trust the crossing forecast?

**2a and 2b · OPH-09 and OW-27.** On the [tested tree](FUTURE.md), X can start with arbitrary door choices throughout the eleven working stations on its side. If the journals follow separated trips, discard 29 pairs at X. From issue 185 onward the most recent 156 payer bits determine the additional receipt count to the next payment to Y and Y’s next 216 receipt and issue pairs starting at that payment, provided the recording continues that far. The bound is sufficient. We have not proved minimality.

[Plan for new openings](BALANCE.md) · [128 releases](balance.json.gz) · [Additional matched control](pair.json.gz) · [Reader](balance.py) · [Native reproduction](balance_acquire.py)

## A wrong prediction with an empty queue

Level 2, seed 1492, two feeder stations, original intake priority. Observer 38 is X and observer 33 is Y. Change only the starting door numbers at 7 and 129 from 0, 1 to 1, 0 on a separate copy. We selected this control after inspecting the original. Both openings give the same first **156 complete receipt and issue pairs** at X. Its unspent receipt balance is zero. Even a reader of the entire X prefix must give the same forecast on both.

| Comparison | Original | Changed opening |
|---|---:|---:|
| X’s next issue to Y | 159 | 159 |
| Payment ordinal from X to Y | 53 | 53 |
| Receipt number at Y | 70 | 72 |
| Y’s very next payee | 96 | 0 |

These are real local ambiguities for X at issue 156. Y has other evidence. X can distinguish the cases on its next receipt. The two complete eleven-reader journals both admit separate trips. The first choices need not already lie on a repeating circuit.

## Why 29 earlier pairs suffice

Remove position 1 and end each path at a collector or on return to 1. Start each trip at X. A trip clears because a vertex visited infinitely often would send to every neighbour infinitely often and hence eventually send to an exit. Each trip visits X at most three times, since X pays 1 once per turn.

At the end of the trip containing X’s 27th issue, X has issued at most 29 times. Each child has received at least nine payments from X. Each grandchild has received at least three from its parent. Each great-grandchild has received at least one. Every internal vertex lies within these three steps of X, so it has issued. On each internal edge at least one endpoint has issued.

At clearance there can be no mutual last payments. The later of two such payments would have to be followed by another issue at its recipient. An untouched leaf cannot form a mutual pair either, since it would have had to spend the incoming payment. On a tree this excludes every directed cycle of last choices. The same reasoning preserves this condition at later clearances. The [extension by one outlet at position 1](FUTURE.md#which-overlaps-matter) now places the continuation in the enumerated forecast family. At X issue 185 the window begins at pair 30, entirely inside that continuation.

## Fresh openings

The registered test used seeds 1478 through 1493, both placements, both priorities and both traversals. Keep issues 156 through 795. A hit means the 156 bits occur in the dictionary. A failure after a hit means either the extra receipt count or the whole Y word is wrong. Each row covers 40,960 windows.

| Feeder stations | Missing key | Hits at zero balance | Failures among these | Hits with strict alternation | Failures among these |
|---|---:|---:|---:|---:|---:|
| One | 40,423 | 527 | 2 | 0 | 0 |
| Two | 416 | 40,542 | 2 | 40,146 | 2 |

The columns overlap. With one feeder station the remaining ten hits have positive balance and all fail. With two stations the remaining two positive-balance hits both succeed. All future windows are complete. At seed 1487 on Level 2 the one-station input gives zero balance at X issue 164 yet four additional receipts precede payment 56 instead of the predicted three.

The 29-pair bound follows from the tree argument after the failed balance test. The [eleven-book comparison](future.py) checks the complete local words against individual trips, allowing arbitrary opening choices. Sixty of 64 two-station releases and none of the 64 one-station releases pass that comparison. On those sixty records, all **36,660** forecasts from issues 185 through 795 succeed. These checks share data with the balance test. Separation is a condition on the continuing records. X cannot certify future separation from its current balance. No physical time per receipt or transit time follows.

Run `python3 -IBS balance.py` here. Use `python3 -IB balance_acquire.py` in the repository environment for both native comparisons.
