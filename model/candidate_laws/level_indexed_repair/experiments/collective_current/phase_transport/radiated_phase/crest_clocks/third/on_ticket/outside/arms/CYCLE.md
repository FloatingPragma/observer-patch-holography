# Two fresh messages give twelve stations an interval to compare

**Observer 0 counts three receipts where 10 counts two. Both can match one immediate return between the marked payments.** If the directed delivery durations survive reversal and repetition, all twelve observers measure the same positive interval in this comparison. The proof allows arbitrary local handling delays. The records alone leave a timing alternative.

Level-indexed repair v0.1. The final law and identification of a physical proper time remain open. [Plan](DOUBLE.md) · [Native runs](double_runs.py) · [Reading](double.py) · [Three receipts at 0](THREE_DATES.md)

## 2a · What the observers recorded

Use the [bounded Level 202 chart](../../../../../../../../../data/L202-321-equal-stock-original.npz), SHA-256 `e5d72bb2418905261940c7cfcdf4a6c0548b8853fa45bbcbca634c82bbff833a`, placement 1 and seed 31000. The archive gives each register's home and lane. Register 0 is observer 0. Put seven units at each of the following stations in ring order, one at the other working registers.

    0 — 3 — 10 — 25 — 12 — 27 — 46 — 31 — 14 — 29 — 16 — 7 — 0

Each odd station starts with bit 1 or 2, alternating around the ring. Its neighbour outside the ring starts with bit 4 or 8, again alternating. These are four reused settings. Each writer can be muted separately. The six outside writers are respectively 8, 42, 44, 50, 48 and 18. The doors and receiving priorities are supplied. No one intervenes after the opening.

1. Each odd station pays both adjacent ring receivers with its own mark. Its outside writer must first receive an actual payment and then answer it.
2. On the second payment to each ring receiver the odd station conveys its outside writer's mark. At 0 the first two labelled receipts carry 2 from 7 and 1 from 3. The second pair carry 11 from 7 and 7 from 3. The new bits are 8 and 4.
3. Reverse both orders. The same senders deliver the same two marked payments to 0 in the opposite order within each pair. The reader checks both ends of all twelve directed legs twice in each mounting.
4. Mute one writer at a time. All 48 contrasts leave the recipient's earlier entries intact and change just the predicted bit. Turning 8's first payment away instead leaves 3's first message intact. Its second payment reaches both 0 and 10 without bit 4. Clearing all labels leaves the door and intake entries intact.

All 30 native openings agree with opposite enumeration and the scalar service through settlement. The two messages on each directed contact enclose a matched payment back through that contact. At each end its entry lies strictly between the two selected entries. The issue at the receiving end and its receipt at the sending end are the same payment by direction and ordinal.

| Local interval | Increase in receipt count, both orders |
| --- | ---: |
| At 0, 12 and 14 between deliveries by either sender | 3 |
| At 10, 46 and 16 between deliveries by either sender | 2 |
| At each of the six relays between issues to either receiver | 3 |

## 2b · What follows in elapsed time?

Assume that dates respect local order, allowing ties. Give each selected directed delivery a positive duration between its issue and receipt. There are two separate stability tests.

* **Reversal.** Within each wave, suppose these durations are the same in both orders up to an overall positive multiplier. On the first mounting each odd station pays the preceding even station first. Each even station hears from the preceding odd station first. Form the sum of durations on the forward legs around the ring less the sum on the backward legs, always taking the odd station as sender. Every receipt difference is nonpositive. Every issue difference is nonnegative and subtracted. Reversal flips all signs. The sums can be proportional only if both vanish. Every local difference then vanishes. The two issues at each sender tie, and so do the two receipts at each receiver. Apply the argument separately to each wave.
* **Repetition.** In one opening suppose each contact takes the same duration in both waves. Subtract the issue and receipt dates of one delivery from those of the next. The receiver interval equals the sender interval. Connectedness now gives one common interval for all twelve. The intervening matched payment and positive travel ensure the interval is positive.

There is no assumption of a common response time, a speed, or an equal duration on different contacts. The interval comparison uses the full set of ordered first deliveries. The control with the door turned lacks two of them.

### Finite tolerance

Express both orders in the proposed comparable units. Let d bound each contact's duration change on reversal and e its change between waves on the measured opening. On either wave the total of the absolute local gaps across both orders is at most 12d by the same sign argument. Choose either adjacent contact consistently for the two readings at each station. Changing contacts can change that local interval by at most the two local gaps combined. Between any two stations take a simple path of at most six edges. Each edge contributes at most e and no station needs more than one change of contact. The two measured intervals therefore differ by at most **6e + 24d**. The books do not supply independent bounds on d or e.

### A different explanation of the same entries

As a consistency witness only, date issues in half-service n at 2n and their receipts at 2n + 1. This gives an interval of four at every station. In both orders move the entire second intake at 0 later by one quarter. Its receipts still precede the next issue. Every entry, matched payment and reversal equality survives. Now 0 reads four and a quarter while 10 reads four. Repetition fails on the two incoming contacts at 0. The dates merely exhibit alternatives. An observer never reads the service index. Distinguishing a change of delivery time from a change of clock rate requires a comparison independent of these same transmissions.

The [pilot comparison](COUNTERS.md) tests what two other payers can establish without those duration assumptions.

## Replay

Run `python -IBS double.py`. With native dependencies run `python -IB double_runs.py`. The [eighteen participating books per run and complete tape digests](double.json.xz) have SHA-256 `e6e6233b0347b0ba25227b959d1aa3aa410c379c09feaf909c6af112743dbcfe` as stored.
