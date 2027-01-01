# Which report changes the answer at 131?

**2a and 2b · Bounded Level 202, seed 1477, opening B.** Observer 131 receives identical payments and the same credit reports from all three direct neighbours, yet two proposed clock readings differ. A report from 174 separates the pair. The same rule misses six of 78 new trials. On those trials even 131's whole record with 174 can miss a distinction. A comparison using three reporters recovers all 234 target counts.

[Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=one-more-mark) · [Reports and new books](reports.json.gz) · [Further registrations](control.json.gz) · [Native acquisition](acquire.py) · [Independent check](check.py)

## The comparison

Use the [gravity team's three-reader comparison](../../../openRSI/switch/transit/intake/dial/radar/BALANCE.md#can-131-read-the-ratio-from-its-own-journal). After 18's receipt 57, call 131's $i$th receipt from 170 $A_i$. Write $N$ for the number of post-cut signed entries at 135 in the causal past of that receipt. The question is how 131 can recover $N$ locally. Its use in a formula for duration is a further hypothesis.

On [the original twelve purchases](../../../openRSI/switch/transit/intake/dial/returns/peer/drift/pulses/FURTHER.md), move one grant from 46 to 14, add seven at each buyer, two at 135 and one at the named buyer. Compare 27 with 31. At $A_{10},A_{17},A_{28}$, 131 has counted 36, 61 and 98 new receipts. The signed positions are 70, 119 and 195. The two prefixes match byte for byte. Register each reporter with 131 on separate copies, requiring identical signed payments. For 96, 168 and 170 **every one of the 98 reported credits agrees** across the two preparations. As a control, switching 27 to 14 gives 168 a difference at the 91st receipt.

The [reconstructed lengths](check.py) are (74, 123, 194) for 27 and (74, 123, 196) for 31. At 131's receipt 98, lifetime credit 121, 174's report first differs, **81 versus 84**. This is the first difference on that channel. Other channels can reveal the distinction earlier.

## Why even a separate origin per trial can fail

Take the proposed dates $O+(i-1)P+f(N)$ at 131 and $jQ+f(N)$ at $B_j$, the $j$th receipt at 170 from 135. In the earlier [C/long6-71 comparison](../../../openRSI/switch/transit/intake/dial/returns/peer/drift/pulses/PAYER.md), $B_{13}$ precedes $A_{10}$ with both lengths 76. Also $A_{28}$ at 194 precedes $B_{33}$ at 196. Eliminate that trial's own offset to get

$$
f(196)-f(194)>18P-20Q.
$$

At the transferred increments $P=46,Q=40$ the right side is 28. The two histories therefore require different ratios of the later to the earlier gap at 131, even with origins free across trials. The earlier gaps are identical. Every deterministic reader of just the matching prefixes gives the same answer on both. This excludes those inputs for this family. For $P/Q<10/9$ the bound alone cannot separate the two values. The [stronger argument with a shared offset](../../../openRSI/switch/transit/intake/dial/radar/BALANCE.md#can-131-read-the-ratio-from-its-own-journal) also allows the increments to vary across candidate formulas.

## One more buyer unit

On the twelve cases, reading **196 if 174 reports at least 84, otherwise 194** gives every $A_{28}$ length. Freeze this rule. Now distribute two buyer units in all 78 unordered ways, including both at the same buyer. Keep both extra units at 135. Repeat each registration on both traversals.

| 174 reports | Cases | Predicted | Reached |
|---:|---:|---:|---:|
| 80 | 27 | 194 | 194 |
| 84 | 45 | 196 | 196 |
| 84 | 4 | 196 | 200 |
| 83 | 2 | 194 | 200 |

Compare buyers **12 and 50** with **0 and 50**. The entire prefix of 131 and all 98 reports from 174 agree. The two reached lengths are 196 and 200. More history on that channel up to this receipt cannot repair the six misses in full.

**Which records suffice?** On the two-unit trials the current pair of reports from 100 and 174 separates the three answers. No single current report from 100, 170 or 174 does. With just 170 registered, four previous or current credit readings at receipt numbers 70, 86, 97 and 98 suffice on this finite menu. With just 100, six suffice at 54, 77, 81, 86, 91 and 98. To check minimality for fixed positions using only one reporter, form all pairs with different answers. Choose an uncovered pair and branch over every position where its reports differ. Repeat until every pair is separated. These selections were found after inspecting the menu.

**A rule that transfers.** Use the established [three-reporter rule](../../../openRSI/switch/transit/intake/dial/radar/balance.py). In each of the 170, 100 and 174 books, use the delivered credit to locate the latest receipt from 135, then identify its matching issue in 135's book. Take the maximum. Every payment from 135 must use one of those three links. Across all 78 new preparations at all three stops this agrees with independently closing the 131 prefix under matched payments. It requires comparing records from multiple registrations. No physical duration or gravity law is established by recovering a count.

Run `python3 -IBS check.py` for the finite comparison. Run `python3 -IB acquire.py` with the reference dependencies to reproduce both archives.
