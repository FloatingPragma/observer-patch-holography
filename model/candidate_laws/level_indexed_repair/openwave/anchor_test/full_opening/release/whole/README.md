# One intervention separates four answers behind the same book

**2a and 2b · Whole Level 0 opening 5007 · OW-03.** Across twelve preparations, worker 35 (W) has exactly the same complete free payment book. Give W three extra units after its 30th receipt and two later questions have **all four possible answers**. Two earlier entries at other workers predict both. This strengthens the [earlier comparison](../README.md) where the free grouping already distinguished the preparations.

[Replay the intervention](https://ldc.floatingpragma.ai/?view=openwave&experiment=whole-book) · [Native books](books.json.gz) · [Acquisition](acquire.py) · [Independent reader](read.py)

## What W can tell

From the [occupied opening](../../README.md), give one unit at 25, clear, give one at the listed bidder and clear again. Then give 96 each at workers 0 and 1 together. Count new receipts from that release. Use ordinary priority first. Among all 38 bids exactly the twelve below reproduce bid 3’s entire free word at W. Preparation writes no entry there. In the free release W hears 28 then 22, repeated 48 times. Each arrives alone. W's own issues also match through clearance.

On a copy, give W three units at the end of the intake containing receipt 30. Then run freely. Each receipt in an uninterrupted group before W’s next issue belongs to the same intake. Write 1 if receipt 31 shares its intake with another receipt, otherwise 0. Repeat for receipt 35.

| Bids with identical free books | Payers 31 and 35 | W’s two answers |
|---|---|---|
| 10 | 28, 28 | 00 |
| 3, 6, 23 | 28, 22 | 01 |
| 16, 19, 29, 30, 34 | 22, 28 | 10 |
| 7, 14, 20 | 22, 22 | 11 |

The next five payers for bids 3, 14 and 16 read **baaba**, **abbaa** and **abbab**, with a for 22 and b for 28.

**Reverse priority.** All three read **babab**. Both selected payers now read 28 throughout. The two grouping answers still give the same table. Repeat with 102 at each donor, or move the intervention to receipt 36 and read receipts 37 and 41. The same comparisons hold.

## Who can predict the answers?

Worker 12 asks whether its own receipt 2 shares an intake. Worker 17 asks about its own receipt 8. Call their answers $x,y$. From W's tenth receipt follow the local prefixes and matching issues by directed payment ordinal. Both relevant groups and their closing issues already belong to this recorded past. The reader compares the books afterwards. The observers never send W an extra message announcing their bits. With ordinary priority the identities alone suffice as well. Worker 28 asks whether its fifth payer was 15 to obtain $x$, and 29 asks whether its fourth payer was 34 for $y$. Only the first test survives priority reversal. On bid 3, the fourth payer at 29 becomes 14 while $y=1$.

| Extra units given at W | First and fifth grouping answers after the intervention | Agreements |
|---|---|---|
| 1 | $x,0$ | 96 / 96 |
| 2 | $x,0$ | 96 / 96 |
| 3 | $x,y$ | 96 / 96 |

A deterministic forecast from W’s free book and the common intervention alone cannot give these four answers. At fixed size, priority and date, any additional report sufficient for both answers on the three-unit trials needs at least four possible values. The two bits attain that bound. It applies to these questions only. This is a classical distinction between preparations. It supplies neither a quantum state dimension nor a proper-time or energy calibration.

## A failed shortcut

On the free copies ask worker 2 for the size of the intake containing its sixth receipt. Ask 22 and 28 who else paid alongside W's twelfth payment to 22 and eleventh to 28, respectively.

| Bid | Size at 2 | Companion at 22 | Companion at 28 |
|---|---:|---|---|
| 3 | 3 | none | none |
| 14 | 2 | none | 15 |
| 16 | 1 | 13 | 15 |
| 23 | 3 | none | 15 |
| 29 | 2 | 13 | 15 |

The first three predictions hold. Bids 23 and 29 break the proposed rule. Even keeping all three reports leaves bids 3, 7 and 10 tied, while W’s three-unit answers distinguish them.

**Scope.** The comparison on bids 3, 14 and 16 and the counterexamples at 23 and 29 were predicted before native measurement. The twelve-way selection, intervention dates and two-bit reader are exploratory. Counts include repeated designs. No service index gives elapsed time. Run `python3 -IBS read.py` to check all 152 free runs and 288 interventions against the local service rule. With native dependencies, `python3 -IB acquire.py` repeats both traversal orders at both priorities and checks the entire decompressed archive. The archive stores equal traversals once.
