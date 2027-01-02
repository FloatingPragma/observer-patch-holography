# Two identical clock records and a reversal

**2a and 2b · OW-03 timing control.** On two copies of the [occupied opening 5007](../../README.md), give one grant at 21 or at 28. In one trial observer 3 hears its first payment before observer 4. In the other, 4 hears first. Both clocks see exactly the same local entries in both trials. A shared sequence of later payments lets us test whether the clocks can assign elapsed times from those entries alone.

[Paid books](../../books.json.gz) · [Exact replay](check.py) · [Earlier five comparisons](../README.md)

## What the two observers can compare

Each grant moves one surplus until collection. Match each issue to its receipt. The first three receipts at 3 are credits 98–100 from 6, 12 and 0. At 4 they are credits 99–101 from 1, 9 and 17. The first two columns below count the passages between successive receipts. The last column compares the **first** receipts. These are causal counts. No passage is assigned a physical duration by the archive.

| Grant | Gaps at 3 | Gaps at 4 | Order on the signed path |
|---|---|---|---|
| 21 | 14, 2 | 12, 4 | 3 precedes 4 by 7 passages |
| 28 | 2, 2 | 28, 4 | 4 precedes 3 by 21 passages |

The [earlier parity rule](../README.md#a-local-alternative) gives exactly the gap numbers in this table as durations. Its ratios at 3 would be 7 and 1. At 4 they would be 3 and 7. It fails both comparisons.

Starting at the second receipt at 3, the two paths share these three successive sections.

| Section | Path | Proposed duration |
|---|---|---|
| Second gap at 3 | 3 → 0 → 3 | $P$ |
| Third receipt at 3 to second at 4 | 3 → 6 → 9 → 4 | $R$ |
| Second gap at 4 | 4 → 17 → 26 → 17 → 4 | $Q$ |

Every one of these seven workers has the same **entire compact book** in both copies, even through the later probe at 18. The opening is shared. Each worker knows its identity, its incoming slots and outgoing doors, the corresponding neighbours and contact ordinals, five-bit masks, receipt counts, its own grants and the clearance cuts. No worker on this section receives an external grant. The compact comparison omits remote funding labels, any extra receipt metadata, a carried account of the earlier path, page contents and delivery marks, idle visits and external timestamps. It does not assert equality of all [possible notebook information](../../../../../SPEC.md).

## The obstruction

Allow a separate clock ratio at each observer. Let $a$ at 3 and $b$ at 4 denote first gap divided by second gap. Suppose the identical books give the same respective ratios across trials after translation to durations on this chain. Clock offsets and an overall scale for each observer in each trial are free.

Assume strictly positive additive passage durations on each path. The first receipt at 4 comes after the first at 3 by the signed difference

$$
D = (a+1)P + R - bQ.
$$

Indeed, from the first receipt at 3, advance to the third, continue to the second at 4 and subtract 4's first gap. The path order requires $D_{21}>0$ and $D_{28}<0$. Thus the following strict comparison is necessary.

$$
\frac{(a+1)P_{21}+R_{21}}{Q_{21}} > b >
\frac{(a+1)P_{28}+R_{28}}{Q_{28}}.
$$

**Even the proportions $P:R:Q$ cannot repeat.** Repeating them would put the same number on both sides of the inequality. This rules out every strictly positive duration per turn and credit parity on the full archive. It also rules out pricing the shared passages using any deterministic function of the endpoint workers' compact books and local entry positions, even allowing separate shared units per trial. The earlier passages can take arbitrary positive times. The proof needs no equality of times on different turns and no global clock.

## A quantitative test and an escape

Suppose $P$ and $Q$ each repeat in common units. Then $R_{21}-R_{28}=D_{21}-D_{28}$. If a passage on the two paths between first receipts costs at least $d$, **the three-passage bridge must take at least $28d$ longer on grant 21**. An independent upper bound below that value would exclude this clock transfer even with extra information at the bridge.

The bound is sharp for these two comparisons. Give each passage one unit and add 12 on the immediate return 3 → 12 → 3. Allow one extra bit reporting whether 12's first receipt after release, credit 92, came from 3. It did on grant 21. It came from 15 on grant 28. If the answer is yes, add 28 on the turn 3 → 6 → 9. Both copies give gaps (14, 2) at 3 and (40, 4) at 4. The bridge costs 31 versus 3. The bit is available from 12's own record. Using it at 6 requires extra information, for example forwarding it when 12 pays 3 and carrying it onward. The replay supplies this comparison after the fact. It establishes neither native forwarding of that bit nor a fit to every other trace.

Run `python3 -IBS check.py` here. It checks the 88 original programmes per intake priority, then verifies this retrospective witness on both priorities. The finding constrains a proposed calibration. Physical passage durations, independent clock rates and OW-03 remain open.
