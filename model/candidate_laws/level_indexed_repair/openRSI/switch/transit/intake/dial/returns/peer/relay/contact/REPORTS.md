# What can 170 tell from one other observer’s reports?

**2a and 2b · bounded Level 202 · q97 · seed 1477.** On two menus of purchases, 170 can use its own signed entries and **four reports from 139** to identify both intervals assigned by the [four-prefix calendar](ELEVEN.md#two-calendars-on-exactly-the-same-books). Even if it keeps every report through the last pulse, no other single registered peer works on this set. The same four readings with the signed entries also identify a later reading at 131 and four payment counts.

This is a finite identification result. The lookup uses the two menus together. A forecast fixed on the first menu made errors on the second. Neither result establishes which calendar, if any, measures elapsed time.

[Replay](reports.py) · [Acquisition](extra.py) · [Three clocks along the route](BRIDGE.md) · [What changes when 75 gets the extra unit](THIRD.md)

## What each observer has

Use [opening A after 18’s credit 57](../PULSES.md#three-payments-before-the-return), ordinary priority. In the existing grant list move one unit from 46 to 14. Add one each at 0, 5, 12, 14, 25, 29, 31, 27, 50, 71 and 168.

* Menu **S** repeats this base and adds one unit in turn at each of the 162 initially stocked addresses except 131 and 170. S33 denotes the addition at 33.
* Menu **D** gives one further unit at 33 on each of these preparations. D33 gives two there. D base repeats S33. The 322 trials include that overlap. No statistical independence is assumed.

At 170 use the second, third and eighth receipts from 135, denoted by $B_2,B_3,B_8$. At 131 take the first, second and sixth receipts from 170, denoted by $A_1,A_2,A_6$. Apply [the three matching conditions](ELEVEN.md#the-observer-comparison). **148 of 161** trials on each menu preserve all three matches. The other 26 trials remain in the archives. All forecasts below are conditional on the matches, a fact checked after the purchases.

At each receipt the registered reader keeps the greatest lifetime credit of its peer that has reached it. A smaller incoming value leaves this reading unchanged. A report here means this local journal entry. Reports can arrive indirectly. A direct acknowledgment and a later disclosure of the books are separate operations. We register one pair per run. The [native reader](../../../../../../../../../experiments/tidal_shape/loops/listener_native.py) checks the physical addresses. Each registration and both traversal orders give identical signed books for each purchase. Repeat traversals also agree on that pair’s reports.

The input at 170 consists of its ordered signed entries after the purchase through $B_8$ and the specified reports, with no purchase label. It starts at credit 16. Compare three answers after disclosure.

1. At $A_6$, what lifetime credit from 106 does 131 retain?
2. How many transfers are on the [longest paths](ELEVEN.md) between successive stops? Check at both readers. Both pairs agree on all 296 matched trials.
3. What two gaps does the calendar give at 170? At $B_j$ count the signed entries reached since the cut at 77, 106, 50 and 71, respectively, as $x_1,\ldots,x_4$. Use $40j+12(x_1+x_2)+30(x_3+x_4)$. The corresponding A increment is 46 and the offset is 105. All 296 assignments pass the [full pulse order check](../../../../radar/dispatch.py).

## What survived the new grants

Before the S additions we selected reports from 75 on the earlier menus. We predicted that a repeat of the base signed prefix and all its reports from 75 through $B_8$ would give 46 at 131, counts 4 then 26 for each reader, and gaps 808 then 4268 at 170. **All 92 new cases with this input passed**. Including the base, 134 trials repeat the signed prefix alone. Nine of those change the assigned gaps.

Before D we formed two lookup tables from the 148 matched S trials. For an input seen on S use the unique answer there. Report unfamiliar inputs separately. A signed prefix through a credit stops on that receipt, before any following issue.

| 170’s prefix ends at credit | Reports taken at 170 | Predicted reading | S inputs | D correct | D wrong | D unfamiliar |
|---:|---|---|---:|---:|---:|---:|
| 31 | 75 at 24 and 29 | 131’s report and both pairs of path counts | 20 | 125 | 5 | 18 |
| 34 | 73 at 19, 26 and 34 | The two assigned gaps | 27 | 120 | 3 | 25 |

The first misses were D104, D106, D141, D178 and D223. The second misses were D141, D221 and D73. Even complete reports from 75 through $B_8$ fail on D102 versus D137. Their second gaps are 4760 and 4712. Reports from 73 fail on S73 versus D73, giving 4466 and 4478. In both comparisons 170’s own signed prefix repeats.

A compact retrospective rule illustrates the risk. Let $d,e$ count receipts among signed entries 17–22 and 23–28, respectively. Let $x,y$ be 75’s reports at 170’s credits 24 and 30. If $y=49$, predict $45+d-e$ at 131. Otherwise predict $46+\mathbf{1}_{\max(d,e)=4}(2\mathbf{1}_{x=47}-\mathbf{1}_{y=53})$. This fits every S trial with a match. It misses 14 on D.

## What the two observers miss

Compare the base with S33, S54 or S75. Both signed prefixes and both directions of the mutual reports agree through the respective last pulses. Even the sequence of 106 reports at 131 agrees through $A_6$. Yet the calendar’s second gap changes from **4268 to 4496**, while its first stays 808. The counts remain 4 then 26. Thus these retained readings cannot define the proposed ratio.

A change can reach a reader without changing the retained maximum. Register 106 with 215. At 215’s credit 16 it reads 39 on the base and 40, 41, 41 on S33, S54, S75. The next issue to 170 is received at 170[31]. The next issue from there to 131 reaches 131[42]. But 131’s own registration of 106 already reads 42 at credit 41, and still reads 42 at credit 42. These are separate matched registrations. This comparison does not assert that every transient signal was identical.

Even the extra reading at 215 is insufficient. S108 and S33 both give 40 there and the same retained readings at 131 and 170 just described. Their second gaps differ. At 170[24], the registration with 75 gives 47 versus 46.

## Why only 139 works on both menus

Across the two menus there are **17,860 unordered pairs of trials** with identical signed prefixes at 170 and unequal ratios. One peer would have to distinguish every such pair. The registration at even 170 admits an odd peer. For the six pairs below, follow the signed ancestry of every receipt, including the common opening. Within a book include all earlier entries. Across books follow each receipt to the issue of the same directed ordinal. The greatest credit of each peer in that ancestry is its report, by the maximum update. An unreached peer contributes zero. The replay checks this reconstruction against the native registrations on these purchases.

| Equal prefixes at 170 | Peers still possible after this and all earlier pairs |
|---|---|
| D176 and D223 | 73, 75, 81, 137, 139, 141, 149, 223, 227 |
| S0 and S50 | 73, 75, 81, 137, 139 |
| S104 and S272 | 73, 75, 137, 139 |
| S73 and D73 | 75, 137, 139 |
| D102 and D137 | 137, 139 |
| S69 and D69 | 139 |

We selected 139 after both menus, then acquired its reports natively. Keep just the readings at 170’s lifetime credits **25, 31, 34 and 35**, omitting 35 if $B_8$ occurs at 34. Group by this tuple and the signed prefix. There are 46 inputs and **one answer to each of the three questions per input**. No extra grant label enters the grouping.

The four positions form the unique smallest fixed schedule. Each row below has equal signed prefixes and unequal ratios. A fixed schedule must include a position from every row.

| Purchases | All credits at 170 through $B_8$ with different reports from 139 |
|---|---|
| S73 and D223 | 25 |
| S112 and S54 | 34 |
| S176 and S223 | 35 |
| S48 and S50 | 29, 30, 31 |
| S137 and D221 | 22, 23, 24, 31, 32, 33 |

Only 31 covers both remaining rows after the three mandatory readings. None of the witnesses in either table adds the variable unit at 139. The conclusion survives removing S139 and D139. The lower bound concerns one peer and a fixed schedule. Adaptive searches in a stored book are a different task.

## Reproduction

Run `python3 -IBS reports.py` here. It reads the [S](extra.json.gz) and [D](double.json.gz) archives with separate registrations for [73 on S](seventy_three.json.gz), [215 on S](forward.json.gz), [139 on S](one139.json.gz) and [139 on D](two139.json.gz). Run `python3 -B extra.py` with the model dependencies to reproduce the archives in both orders. The acquisition writes a missing archive only when invoked with `--record`.
