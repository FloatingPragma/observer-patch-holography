# C3 can time both grants on its own book

**2a and 2b · Level 2 and bounded Level 202.** At the end of H’s three-station branch, C3 uses only its own payments and receipts. It admits the last two preparation units together or separately. On its next receipt it admits two more units in either case. H then sees **010 or 001** from that branch. P can tell which by reading one H report. Without the test, P’s full records agree even when the reporting partner is changed.

## A different preparation

The [earlier comparison](../README.md#can-c3-use-its-own-clock) admitted one unit at H payment 66 or 67 in orientation one, 69 or 70 in orientation two. C3 has the same 18 entries on both dates. Its ninth and tenth receipts bracket that gap at H payments 60 and 68, or 64 and 72. No new entry can trigger the old choice.

Keep the [same release](../../../README.md) with the two door orientations equal. Count C3’s payments and receipts separately from opening. For each row choose either starting payment $i$. After finishing payment $i$ and each successive payment listed by the sequence, admit the indicated units at C3. Test on C3 **receipt $i+1$**. Every admission follows a completed local event. No service batch is interrupted.

| Orientation | $i$ | Together | Split | Corresponding H comparison $j$ |
|---|---|---|---|---|
| 1 | 9 or 12 | 1, 1, 2 | 1, 1, 1, 1 | 64 or 85 |
| 2 | 7 or 10 | 1, 2 | 1, 1, 1 | 54 or 75 |

For example after payment 7 both get one unit. After payment 8 one gets two units and pays a collector then M. The other gets one, pays the collector and receives its final unit after payment 9. The same test on receipt 8 therefore falls at H payment 54 or 55. H’s count is used only to compare records.

## What another observer predicts

At $j$ before the test, the available work agrees at **all eleven stations** on matched copies. C1, M and C3 can pay one, zero and one jobs respectively. Only the together preparation has already completed C3 → M → C3. Its next payment goes to a collector. The split preparation pays M next. The [same prediction from that single payment](../README.md#what-moves-a-reply) works without changing any conversion.

| $j$ | H credit on P’s direct receipt $j+2$, together / split | Jobs H can pay then, together / split | One intake later, both |
|---:|---:|---:|---:|
| 54 | 99 / 98 | 958 / 957 | 956 |
| 64 | 117 / 116 | 946 / 945 | 944 |
| 75 | 136 / 135 | 932 / 931 | 930 |
| 85 | 154 / 153 | 920 / 919 | 918 |

Only one direct H report changes. Omit the test, use one unit, or wait for receipt $i+2$ before admitting two. In all three controls, P and H agree across preparations through settlement, including P’s readings on all five tested registrations. In orientation two, even all eleven completed ordinary books and both directions of all five reports agree. In orientation one, M’s book differs. C3’s funding log distinguishes the preparations in either orientation.

**Why use the payments too?** If C3 admits at most two units per fresh receipt and nowhere else, it spends everything by its next service. One available job in both copies at $j$ then requires a fresh M receipt in both. In the split copy M’s next door points to C3. M could have just paid C3 and returned to that door only by making three payments. It can make at most two, one funded from each neighbour. This rules out that restricted preparation for this exact pair of tickets.

The laboratory still supplies the opening, funding and choice of rule. This establishes a local timing contrast at equal job counts. It does not establish quantum interference or a freely oscillating source.

[Records](leaf.json.gz) · [Native acquisition](acquire.py) · [Independent replay](check.py)

Run `python3 -IBS check.py` or reproduce with `python3 -IBu acquire.py` using NumPy and a C compiler. Both placements, priorities, orientations and starting payments give 16 paired tests, 48 paired controls and 416 stopped copies. Each native run is checked in both traversal orders. Records retain funding entries, direct reports, branch replies, job counts and digests covering every ordinary book, registered history and stopped payment record.
