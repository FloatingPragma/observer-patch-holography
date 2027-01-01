# Two answers in one release

**2a and 2b · Level 2 and bounded Level 202.** P (observer 0) can read both choices from H in one run. P needs its own fourth and ninth receipts. Keep the [same preparation, H registration and five payments of E](../README.md). The laboratory changes when two stations may pay. It adds no grants or contacts and uses the same schedule for all four sources.

| Source | H date at P receipt 4 | H date at P receipt 9 |
|---|---:|---:|
| 00 | 5 | 10 |
| 01 | 4 | 10 |
| 10 | 4 | 11 |
| 11 | 5 | 11 |

The first date says whether the sides agree. The later date minus ten gives the first side. This predicts the answer to Y on the same preparation. For example, 4 and 11 mean the first side was C and the second D. The two readings jointly recover all four ordinary alternatives. This comparison supplies no evidence of incompatible quantum measurements.

## What the laboratory changes

Count H’s direct payments to P after E. Each of the first four occurs in a pair of service batches. P’s lane goes first, then H’s. Each authorized payer spends up to three available jobs, with receipts booked in the given intake order. Withhold these three permissions on side C.

* In the pair containing H’s second payment to P, skip L in P’s lane.
* In the pairs containing H’s third and fourth payments to P, skip S in H’s lane.

After the fourth pair allow ordinary service to settlement. The laboratory supplies the permissions in advance. The payment ordinals identify their position in the records. P sends no remote instruction. No conversion from the order of batches to elapsed time is used.

The delay preserves the first answer. It changes when S can return a payment to the head of C. If L advanced during the preparation, L pays S at its first opportunity and S reaches the head before either of its skipped opportunities. Otherwise L pays S only on its third opportunity, so S has to wait. **H can check which side paid.** Between H’s fourth and fifth payments to P, H receives from P and D in every case, and from C exactly when the first choice was C. Its date advances from 8 to 10 or 11. P reads that date on the fifth direct payment from H.

## How many permissions matter?

Restoring any one or more of these three permissions restores P’s entire original E record. Without the delays, the fifth direct date is always 11. With all three delays, P’s ordinary payment and receipt entries still agree across all four sources. The dates carried by H distinguish the alternatives.

For P registered with H alone, three omissions are minimal **within this family**. Keep E fixed. Select in advance up to two of the 56 opportunities at the fourteen branch stations on C and D in the first four pairs. Of 1,597 such plans, 25 yield one distinct P record, 1,482 yield two, and 90 yield three. No plan yields four. This bound leaves other instructions and adaptive schedules open.

The [reader](check.py) counts payments for each plan through H’s seventh direct payment. Both buyers can always pay their triples this far. Their ordinary exchanges with P’s other branches are independent of the source. H is the only entry for H dates into P’s branches. After seven pairs every station has made the same number of payments across all four preparations for each fixed plan. The same starting balances and cyclic doors therefore give identical remaining balances and next doors. H’s receipt count agrees too. No later H date differs at P. An older date from a different partner can still arrive under another registration. This argument applies to both placements, intake orders and allowances.

Run `python3 -IBS check.py` for the bound and the comparison of the two observer books. Run `python3 -IB acquire.py` with NumPy and a C compiler for the [256 native releases](books.json.gz), including every subset of the three omissions and a repeat with the source exchanges and final traversal reversed. Keys give the two source bits followed by three flags in the order above. With all permissions restored, all twenty ordinary books and both directed reports agree with the earlier E archive. Every subset preserves each station’s full ordered list of payments.
