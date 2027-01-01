# What 16 could know when it paid

**2b · Bounded Level 202, q97, the two short sources.** Observer 16 reads 73 from 33 and pays 33 and 7 in succession. Everything in 16's journal agrees on two preparations through both payments. The [four-reader comparison](../PAYER.md) nevertheless assigns their dispatches different separations if the flight durations stay fixed. No rule on that local journal can give both answers at the moment of issue.

[Prediction](PLAN.md) · [New journals](prefixes.json.gz) · [Order check](read.py) · [Follow-up prediction](CONTACT.md)

**[Follow-up at 29 and 18](RECEIVER.md).** Charging a fixed gap per actual receipt at 29 requires variable delays under a periodic intake clock. Keeping one slot per neighbour fits all 10,912 receipts. Observer 18 can keep the same spacing between sends if the two flights differ.

## Who could tell the difference?

Register 16 with 33. At the specified close U on 16's own book, give one unit to 52 or the immediate budget to 54. The budget is one at U8 and U14, two at U60. Supply the balance after the first reply. In each case 33 hears 16 and then the funded sender. It reports the same new count to 16 either way.

| Stop at 16 | Report from 33 | Next issue ordinal to 33, then to 7 | Date at 33 minus date at 7, in units of 1/1024 |
|---|---:|---|---|
| U8 | 73 | 37, 38 | 1552 with 54, 1554 with 52 |
| U14 | 88 | 43, 44 | 1562 with 54, 1564 with 52 |
| U60 | 207 | 89, 90 | 1642 with 54, 1644 with 52 |

The last column applies the earlier convention. Each reader dates successive intakes with period 12 and adds one per subsequent receipt in the same intake. At 33 the correction for **every** receipt is ε times the number of earlier payments from 52 before this intake, with ε = 1/512. The corresponding date at 7 has no such correction. The numbers in the last column are differences between computed dates. Neither observer has measured seconds.

All twelve comparisons give identical [journals at 16](acquire.py) from the opening through both issues, including local grants and the 33 marks. At 7 the local payment words through the matched receipt agree. At 33 they differ. These are two short openings, Early and Late on each, and three choices of stop. Reversing the work order gives identical journals.

Write $T_{33},T_7$ for these arrival dates and $f_{33},f_7$ for the corresponding flights out of 16. The implied separation at 16 is

$$
(T_7-T_{33})+(f_{33}-f_7).
$$

With both directed flights held fixed across a pair, paying 52 instead of 54 reduces this gap by ε. A single answer from 16's local prefix must err by at least ε/2 on one copy. This conclusion uses the stipulated registrations and clock comparison. A separate announcement, a different registration, a retrospective date or a change in the flight difference can change the inference.

## The price of consecutive issues at 52

Use all 54 distinct payment lists of the [earlier test](../PAYER.md). On the two receiving clocks keep the earlier correction at 33 and subtract cε from the corresponding formula at 35. Match 52's issues through doors 1 and 2 to 35 and 33 by ordinal. Assume equal flights from 52 and a fixed positive separation τ between adjacent issues in each uninterrupted run at 52.

| Order at 52 | Occurrences with both dates available | Necessary comparison |
|---|---:|---|
| 120, 012 or 12 | 942 + 536 + 488 | 35 first, τ = cε |
| 201 | 894 | 33 first, 2τ = (1−c)ε |

Thus **c = 1/3 and τ = ε/3**. The previous midpoint fits the order but fails the two-to-one ratio. With unequal constant flights, the rows fix $c+(f_{52\to35}-f_{52\to33})/\epsilon=1/3$ and still give $3\tau=\epsilon$.

Holding c at one third, the [full check](read.py) constrains **all 17,018 consecutive issue gaps** at 52 through settlement, including those involving the third payee. All other flights cost two except 16 ↔ 33. Even common receipt dates accommodating both 3¾ and 4¼ on that link remain possible on each list. These are separate consistent assignments after the fact. They do not make the issue gap at 16 a function of its journal.

## Keep the correction on the contact that supplies it

The [follow-up](CONTACT.md) changes one rule. At 33 and 35 use the correction only on an arrival from 52. Every other receipt has its original uncorrected date. This can be evaluated on arrival. A payment from 16 is now dated independently of which neighbour made the previous extra payment. A [separate experiment with another registered peer](../THIRD.md) changes the available records, including what 7 can distinguish.

At 16 let Uj be the closing receipt before the next issues to 33, 7 and 29, with j from 0 through 71. Date that receipt at 12j in the earlier convention. The first two recipients date those payments at $12j+5.5$ and $12j+4$. If 16 uses the same issue spacing τ as 52, subtracting the two readings forces

$$f_{33}-f_7=1.5+\tau.$$

Take $f_7=2$ and impose reciprocity on 16 ↔ 33. Every other flight costs two. The three consecutive dispatches then have dates $12j+2-\tau$, $12j+2$, $12j+2+\tau$ on 16's reconstructed clock. The third arrival at 29 must be at $12j+4+\tau$. The order test checks whether there is room for it in 29's recorded history. It does not measure a clock reading at 29.

The [transfer check](transfer.py) additionally fixes the dates of 52's dispatches through run 85 using the [third receiver calculation](../THIRD.md). For run b and issue ordinal z after the cut, use $12b+4.5+(z-2)\tau$. At 79 the registered count from 52 locates the run on the eight later releases. On earlier lists the run is reconstructed from the matched payments. The passive registrations are on copies. No single record contains all the forwarded marks.

**Result.** The new comparison passes with $\tau=1/1536$ and $f_{33}=3.5+\tau$. After the initial Late case, the same choices worked on the other 53 earlier lists. The [additional check](transfer.py) with both senders' dates fixed passed on all 54 and on eight further lists from the third receiver experiment.

| Payment lists | Matched payments through settlement | Triples from 16 to 33, 7 and 29 | Payments from 52 to 79 in the window |
|---|---:|---:|---:|
| 54 earlier | 2,482,662 | 3,888 | 4,102 |
| 8 further | 301,536 | 576 | 608 |
| **62 total** | **2,784,198** | **4,464** | **4,710** |

The totals count repeated prefixes in different histories. They measure the scope of the check. The 4,464 arrivals at 29 admit the dates predicted above without violating any local order. The next test needs an independent reading at 29 that can exclude a different spacing.

The shift and the fraction of an issue constrain the **relative** calibration. ε, the original period 12, the intake spacing, the reference flight and reciprocity are stipulated. A strict fit in a finite experiment still allows small changes in ε here. At the shared endpoints the formulas agree identically as ε varies with $3\tau=\epsilon$. The remaining inequalities are strict. Keep the other arrival dates and perturb the named ones and flights continuously. A sufficiently small change preserves the order on this finite set. Thus a fit cannot select a unique physical duration or distance.

## How to check the records

Run `python3 -IBS test_issue_pair.py` for the matched journals, the two receivers' words and the midpoint control. Run `python3 -IBS read.py` to check all adjacent gaps at 52 on the earlier lists and both correction rules. Run `python3 -IBS transfer.py` for the 62 lists with both senders dated in their stated windows. The [native acquisition](acquire.py) uses the environment of the [parent experiment](../README.md) and runs with `python3 -IBu acquire.py`. It checks every payment word against the existing forks, then compares both enumeration orders.

For each uninterrupted run of issues at 52 the solver represents the first arrival by a variable and the remaining ones by that variable plus their known offsets. All three outgoing flights from 52 have equal cost. Substitution in every [strict order inequality](../common.py) gives a smaller graph. The check verifies that the graph has no directed cycle and that every fixed date on a shared variable agrees. It then applies the original order solver in units of 1/3072, including constraints outside the dated window. An issue date is the corresponding receipt date minus the proposed flight. No scheduler count enters the comparison.
