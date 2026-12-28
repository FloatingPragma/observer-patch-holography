# How to count payments when the first three tasks are free

**Observer 33360900 received 53 payments during the inquiry. Its work prices before and after imply 33 issues to each neighbour.** The independent payee books confirm all three counts in every one of 24 settings of the [source experiment](../late/README.md). The same counts occur with the funding batched and separated even though the two schedules give different answers at detector 32674305.

## Read one target at a time

Use an isolated copy at each endpoint. Hold recipients, allow the payer to issue and add one grant only after each refusal. With enough available units, the price of the first issue to every neighbour can be zero. Continue until every target has been paid at a **positive cumulative grant count**. This costs at most four grants even at an empty payer. The number of free issues before the first refusal can be large.

If a target starts at rank $r=0,1,2$ and the holding is $s$, its next issue after $k$ complete turns needs cumulative funding

$$P_k=\max(0,2+r+3k-s).$$

On any occurrence with $P_k>0$ subtract three for each earlier issue to that target **in this challenge**. The adjusted price $a=P_k-3k=2+r-s$ can be negative. It is a difference computed from ordinary nonnegative costs. The minimum of the three adjusted prices gives $2-s$.

**Count rule.** Let $F$ be new receipts plus direct grants inside the scientific interval. Let $N_v$ be issues to target $v$ and $n$ total issues. The door rank changes by $3N_v-n$. The holding changes by $F-n$. Subtract to obtain

$$3 N_v=F+a_v(\mathrm{end})-a_v(\mathrm{start}).$$

This uses no scientific debit reading. Subtract two such equations to count directed differences without $F$. [Lean proof](../Circulation.lean) · [Original circuit experiment](../README.md)

## 2a and 2b · The reading and its controls

After the capture at 33360900 admit all 46 grants to its single retained unit and stop before the first issue. Take a price panel on a copy. Take the next on clearance of the unprobed run. The target order is 33363971, 33360903, 33360925. Initial adjusted prices are $-45,-44,-43$. Final prices are $1,2,3$. The intervening 53 credits exclude the already admitted grants. Hence $(53+46)/3=33$ per target. No elapsed time is assigned to the ordered admissions.

The [64 panels](panels.json.gz) include 16 standards at holdings 0, 1, 2, 3, 4, 5, 6 and 194 for two receipt priorities, and two panels per burst. The opening burst probe pays its first 46 tasks without a further grant. Using every nonempty prefix of those free issues as a shorter interval gives 1,104 comparisons, including 744 with unequal counts. These are nested parts of a destructive challenge. The 24 scientific runs are separately checked against both ends of the original contacts. Counting transfers alone still leaves their order and the physical identity of the excitation open.

[Plan](PLAN.md) · [Reader](check.py) · [Native acquisition](probe.py). Run `python3 -IBS check.py` then `python3 -IB probe.py` with NumPy and a C compiler for the native replay at collar widths nine and thirteen.
