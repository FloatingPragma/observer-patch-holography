# Which part of an echo survives a change in receiving priority?

**2b · Complete Level 4, seed 1477.** Ada’s reply from observer 25
crosses her threshold at receipt 2,448. Process the same incoming
messages in reverse priority and the reply crosses at **2,450**.
Both readings belong to the same group of three arrivals.

The [original releases](README.md) predict every one of **26,608**
turns at eight partners and the corresponding returns at Ada under the
changed priority. The partner receipt changed 15,514 times and Ada’s
return receipt changed 22,501 times. Both remained in their original
intake on every call. A measurement of delay that uses the raw receipt
number alone can therefore respond to the way the reader processes
messages.

## What the observers compare

Use [the reserved sample](REORDER_PLAN.md). Ada asks when a partner
first reports at least s of Ada’s receipts and when that partner
receipt first comes back in a mark at Ada. Keep the same s, from 61
through 3,399. The physical payment at Ada’s receipt s can change.
This inquiry tracks a **credit threshold**. The partners use passive
stamp counters on separate identical copies, including the same-lane
placements described in the [original replay](read.py). Exclude
neighbour 7 as before.

An intake is a maximal uninterrupted run of receipts in one observer’s
journal. At stock four each nonempty reception finances at least one
issue at the next eligible service. Two nonempty intakes are therefore
separated in that book. An empty opportunity leaves no such record.

## Why the group is fixed

1. At [ordinary service](../../../service.c) each sender pays from its
   holding and cyclic hand. No issue can intervene between two messages
   of one intake. Reordering those messages preserves each closing
   holding, hand and receipt count. By induction the same transfers
   reach the same groups at every subsequent service.
2. The mark known at the close of an intake is the maximum of the old
   mark and those delivered, or the author’s new receipt count on its
   own book. Either value is independent of incoming order. All later
   issues therefore carry the same marks. This proof concerns the
   specified counters. It need not preserve every other notebook field.
3. The partner’s first qualifying receipt can move within its group.
   No partner credit between the first and last receipts of that group,
   excluding the last, can be exported. Consequently the first qualifying
   group on Ada’s return is invariant as well. Comparing the first credit
   of the group removes the effect of priority on this reading.

In Ada’s first qualifying group let a be the first credit and f the
number of incoming marks that fall short. Every return lies between a
and a+f. If local incoming slots may be permuted arbitrarily, each of
these positions can be attained on that individual call. Place the
desired number of short marks first and a qualifying one next. All
payers in the group are distinct. Choices for separate calls need not
be simultaneously attainable with one fixed priority.

| Possible receipt positions per call | Calls |
|---|---|
| 1 | 4,054 |
| 2 | 6,666 |
| 3 | 15,888 |

## Withheld transfer and limits

The [reader](reorder.py) matches the original signed payments by contact
and ordinal. It reconstructs the individual marks delivered by the payers
and searches each group backwards. Only then does it settle the reversed
preparation and open the new native stamp counters. Of Ada’s returns,
115 moved one receipt earlier, 4,107 stayed put, 6,551 moved one later
and 15,835 moved two later. The tested reversal changes all receiving
priorities. The bounds for arbitrary permutations are the finite
implication above. [Per-partner results](reorder.json)

This is a transfer from completed records. The prediction holds across
all strictly increasing clock datings that respect the paid order.
The [fixed-flight alternatives](README.md) still reproduce the original
records. Waiting and propagation within the groups need separate
calibration. For a related direct acknowledgement on bounded Level 202
see [N’s two incoming replies](../../collective_current/phase_transport/paired_clock/period_bounds/dispatch/paired_tours/ACK.md).

Run `python3 -IB reorder.py` here with NumPy and a C11 compiler.
