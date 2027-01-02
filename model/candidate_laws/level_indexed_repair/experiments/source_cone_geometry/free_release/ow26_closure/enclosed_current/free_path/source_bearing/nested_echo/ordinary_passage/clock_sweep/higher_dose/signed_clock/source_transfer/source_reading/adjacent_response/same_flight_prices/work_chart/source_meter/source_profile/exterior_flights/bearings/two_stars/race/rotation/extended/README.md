# What if the observers keep the next receipt?

**2a and 2b · bounded Level 202, seed 1477.** The [three-reader
test](../JOINT.md) took the first three new receipts at 3, 21 and 65.
Continue through the last receipt of each complete single release, with
8 registered separately at each reader. A common timing account remains
possible, but its smallest handling allowance rises from **32** shortest
flights to **88** on the first menu and **164** on the broader menu.
[Overlapping releases](../overlap/README.md) break the account entirely.

| [Preparations](../README.md) | Trials | Gaps | Fourth receipt at 3 / 21 / 65 | Fifth at 3 / 21 / 65 | Sharp allowance |
|---|---:|---:|---|---|---:|
| A, one grant | 33 | 226 | 13 / 2 / 7 | 0 / 0 / 6 | 88 |
| All complete A and C serial tests, including the first row | 11,517 | 81,530 | 5006 / 698 / 2479 | 2115 / 0 / 2130 | 164 |

## What the allowance means

Assume a fixed positive travel time per directed link and a fixed
nonnegative wait at each turn, indexed by payer, handler and next
recipient. Time a gap from receipt to receipt, including the first
wait. Normalize by the shortest flight. Require identical books at a
reader through a given receipt to give identical ratios of the earlier
gaps of that release. This permits different units. A single gap gives
no ratio. The search asks how small the largest wait in one table can be.

For the lower bound take pairs of trials with the same full registered
journal through the chosen receipt. One gap follows the identical path
of turns on both copies. Its duration is positive and repeats under
the table. Thus the other gaps must match even in absolute duration
in the table's units. Subtract their sums of flight and wait times.

For A, add just four differences, taking the first donor minus the second.

| Reader | Donors | Gap between new receipts |
|---|---|---|
| 21 | 10 and 12 | 2 to 3 |
| 65 | 12 and 10 | 2 to 3 |
| 3 | 25 and 27 | 3 to 4 |
| 3 | 10 and 86 | 3 to 4 |

After cancellation one wait at 3 → 10 → 3 equals a sum of 88 flights
and 89 nonnegative waits, with multiplicity. On the larger menu 38
weighted differences give 164 flights and 165 waits. The coefficients
in [small5.json](small5.json) and [proof.json](proof.json) give reader,
number of new receipts, zero-based gap, two grant lists and signed
multiplier. Every grant clears before the next. All comparisons used
for the bounds have [full native prefixes](full.json.gz).

For the matching upper bounds give every flight unit duration and use
the listed waits, zero elsewhere. The [replay](read.py) checks **every**
prefix from three new receipts onward. Even grouping by just the reader,
its signed payment word since release and its reports of 8 preserves
the absolute gap lists. The broad table can group all reports below
54 with 54. These checks use 18 and 23 groups respectively. They suffice
because equality of the full records on these trials implies equality
of those shorter lists. The tables witness feasibility under the stated
assumptions. Observers have yet to measure the flight and handling split.

Run `python3 -IBS read.py` here. With the model Python and NumPy,
`python -IB native.py` rechecks all 54 registered prefixes used by the
two certificates in both traversals.
