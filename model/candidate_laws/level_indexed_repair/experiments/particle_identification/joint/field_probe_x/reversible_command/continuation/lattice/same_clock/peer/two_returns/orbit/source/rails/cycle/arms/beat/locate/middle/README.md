# The middle reader separates two identical bills

**2a and 2b · Level 2 and bounded Level 202.** At P’s **67th receipt from H**, the credit reported from M is **27 for one unit in the middle** of C and **28 for three at its far end**. One receipt earlier both reports read 25. P’s earlier records agree. The difference of one persists through settlement.

On these two [price trials](../README.md#two-ways-the-inference-can-fail), even the complete payment books and mutual credit reports at P and H agreed. Register P with [M](../../terminal/check.py) instead. M is the middle worker C2, index 7 in the [eleven-station list](../../README.md). H still pays P and carries the latest known M credit. Registration changes no payment.

## How much does P learn?

After H’s 64th triple of payments, distribute zero through three additional units among C1, C2 and C3. The digits in a label give these amounts in order. Hold the opening fixed. The 20 possible allocations give **19** distinct complete P books with H’s credit. M’s reports distinguish **all 20**. The table gives the first sufficient prefix of the reports carried by H, starting at its payment 65. One fewer leaves 19 possibilities.

| Near door orientation | Extension orientation | Last H payment required | P’s own receipt number at H payment 67 |
|---|---|---:|---:|
| 1 | 1 | 85 | 118 on Level 2, 117 or 119 on the patch |
| 1 | 2 | 78 | 118 on Level 2, 117 or 119 on the patch |
| 2 | either | 80 | 117 |

On the patch 119 is the reversed priority case. P can also omit both orientation labels. Keep the positions of the first two changes in M’s delivered credit before the grant, then read reports 65–85. No two allocations produce the same combined record in this census. This tests distinguishability with a supplied menu. Neither registration gives P access to M’s own book.

## Timing control

At cut 64, labels `101` and `030` give different M reports on H payment 66. Waiting until payments 112–139 loses this difference under both registrations. Shift the grant to cut **66 for near orientation 1**, or **67 for orientation 2**. Then even P’s entire payment word and every delivered date agree through settlement under both registrations. The two alternatives spend two and three units respectively. P cannot generally weigh the input by this method.

[Compact records](dates.json.gz) · [Native acquisition](acquire.py) · [Independent replay](check.py)

Run `python3 -IBS check.py`. For native reproduction use `python3 -IBu acquire.py` with NumPy and a C compiler. The records retain the two 21-report strips and one digest per trial over all payment words and both directions of both registrations. The replay reconstructs these from the original openings and cross-checks earlier shared cases. Each registration uses a separate matched release. The 320 allocation trials and 32 timing controls cover both placements, both orientations at each of two doors and both receiving priorities. Each was checked under both traversals.
