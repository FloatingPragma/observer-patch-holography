# One bit at 16 resolves the two return orders

**2b · Bounded Level 202, q97.** At 52 the Early and Late journals agree. At **16** they differ on the second operation after the preparation cut. The [six returns](README.md) require an extra $3\tau$ somewhere in the comparison. Keep every flight fixed and give the extra interval to the observer who can tell the difference.

## What 16 does

Start at the supplied cut on 16's own book. The first event is a receipt from 7. Remember one bit on event two.

| Second event at 16 | Bit | Date the receipt from 33 in group j at |
|---|---:|---|
| Send to 7 | 0 | $12j$ |
| Receive from 33 | 1 | $12j+3\tau$ |

Keep all sends at their earlier dates. The receipt from 7 remains at $12j-2$. The gap $d_{16}$ therefore grows by $3\tau$ in the second case. The gap $d_{18}$ stays at two. This exactly cancels the change of send order at 33 in the [reverse sum](README.md). No bit needs to reach 52. On this chart taking an extra $3\tau$ before the last receipt also leaves $3\tau$ less between that receipt and the first send.

This value is necessary if only this one receipt offset may change, the Late offset stays fixed and the other intervals and flights stay fixed. Other choices can move the correction elsewhere. The one bit is already recoverable from 16's record.

## The other three observers

Use the [earlier four clocks](../RECEIVER.md) with the change at 16 above. Keep $\tau=1/1536$, the two exceptional flights at $3.5+\tau$ on 16 ↔ 33 and $2.5-\tau$ on 18 ↔ 35, and every other flight at two. Here each observer counts intakes locally. A receipt after a send begins a new intake. Add twelve times the local group number to each offset.

* **33.** The first intake after the cut is group −1. Send to 54 at 8.5 and to 52 at $8.5+\tau$. When paying 16, read the issue rank within this run of sends. If it is the first send, use $8.5-\tau$. If it is the third, use $8.5+2\tau$. These give the same positive spacing for the two orders. The outgoing door and current rank suffice.
* **35.** Start at group −2. Pay 56, 18 and 52 at $9.5+\tau$, $9.5+2\tau$ and $9.5+3\tau$.
* **52.** Start at group −2. In each group assign the receipt from 33 offset $-1.5+\tau$, from 35 offset $-0.5+3\tau$ and from 79 offset $0.5+5\tau$. Only the incoming door and group number enter the calculation. The third slot is an extrapolation of the first two. Keep the [earlier sending rule](../../THIRD.md).

At 33 and 35 the earlier receipt dates still use the correction only on direct receipts from 52. The flights from 33 and 35 to 52 both cost two. The proposed dates on arrival differ by $1+2\tau$ on both preparations.

## Checks and limits

On all 62 payment lists, the [direct check](quick.py) compares the date of every matched return from 33 to 16 in the overlap. Without the bit, the correction needed is zero on all 2,232 Late returns and $3\tau=1/512$ on all 2,232 Early returns. With the bit, the two ends agree. The list at 52 includes 2,682 receipts from 79 in the tested window.

The [full check](adjust.py) imposes the readings at both ends where available. Its 185,298 dated local events refer to 123,298 distinct payments counted across copies. The full order passes for all **2,784,198 matched payments** through settlement. The code sets each clock from its own word one contact at a time. Matching by ordinal and testing the whole order happen separately. The inclusive windows below count groups at each reader.

| Observer | First intake index | Receipt groups | Send groups |
|---|---:|---|---|
| 16 | −1 | 0 to 86 | 0 to 71 |
| 7 | −2 | −1 to 71 | −1 to 70 |
| 18 | −2 | −1 to 70 | −1 to 70 |
| 29 | −1 | 0 to 71 | 0 to 71 |
| 33 | −1 | 0 to 85 | −1 to 70 |
| 35 | −2 | −2 to 70 | −1 to 70 |
| 52 | −2 | 0 to 71 | −2 to 85 |

Run `python3 -IBS quick.py` for the contact test and `python3 -IBS adjust.py` for the complete ordering. The comparison was chosen after seeing the mismatch. The local cuts, origins, periods, spacing and flight prices remain supplied. Agreement establishes consistency on these histories. A physical calibration still needs an independent clock or work comparison.
