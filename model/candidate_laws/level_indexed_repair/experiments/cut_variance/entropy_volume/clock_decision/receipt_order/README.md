# Does the signal arrive early because 66 sorts its mail differently?

Observer 45 sends two consecutive signals three of its own clock credits apart. On placement 11 of bounded Level 202 opening 1500, observer 66 receives them one of its own credits apart. On the seven other placements and all eight placements of the held opening 1501, it receives them three credits apart. The difference survives every possible ordering of 66's three incoming doors. [Enrolled comparison](PLAN.md) · [Paid books and groups](receipts.json.gz)

| What 66 records, from the eighth signal through the ninth | Gap on 66's own receipt clock |
|---|---:|
| Opening 1500, placement 11: 45, 45 | 1 |
| Opening 1500, other placements: 45, 43, 95, 45 | 3 |
| Opening 1501, all placements: 45, 43, 95, 45 | 3 |

**2a · The clock measurement.** Repeat all sixteen placements under each of the six fixed orderings at 66, starting each altered preparation from its opening. At the registered ordering the whole source and probe books reproduce the archived payments. Under reranking, every other probe book stays byte-identical. Observer 66 keeps the same inventory of payments and payloads, decoded by neighbour. Reversing the incoming priority of observer 26 alone leaves the enrolled books at 45 and 66 unchanged on all sixteen placements. On the same training opening, the third-to-fourth and fourth-to-fifth gaps at 66 do depend on its ranking: the pair changes from (2, 3) to (3, 2). The clock can resolve the intervention. [Source and probe](../../material_probe/README.md)

**2b · The order the two observers can compare.** At the registered priority the fresh probe grants go to 26 and 144. Observer 66 starts the probe at clearance with one retained unit. Every positive receiving visit brings one to three new units. Each is paid out at its next issuing opportunity, before the next positive receiving visit. Consequently 66 can recognize each incoming group in its own book as one uninterrupted run of receipts between issues. A separate one-visit-at-a-time acquisition checks the group boundaries. The observer needs only its paid book to recover them. [Acquisition](receipt_orders.py)

Write *Gᵢ* and *Gⱼ* for the groups containing the eighth and ninth signals. To count the gap, count the receipts after 45 in the first group, all intervening groups and the receipts through 45 in the last group. For a fixed order this equals the size of *Gᵢ* plus the intervening sizes, plus the difference in how many companions precede 45 in the last and first groups. Here the endpoint groups are both singletons on all sixteen preparations. The clock difference therefore survives even a separate internal reordering of every measured group with those memberships held fixed. The native runs test all six *fixed* priorities. The two extra receipts on the controls come from two distinct intervening groups.

This closes the incoming-priority explanation for these two signals. Which service answers a return request still matters. An independently calibrated travel or free-motion comparison is needed to interpret the timing as gravity. [Direct and relayed replies](../return_probe/README.md) · [Prices for the next service](../../local_work/README.md)

Run `python3 -I -S -B read.py` here to verify the groups, the source question on 45's own clock and every consecutive gap. Run `python3 -I -B receipt_orders.py` to reproduce the native priority comparisons and remote controls.
