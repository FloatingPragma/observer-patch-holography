# What is the least work for nine replies?

**One captured grant bought nine completed exchanges between N (32674335) and K (32674328).** Both endpoints had advanced 25 receipts by the ninth answer. The first and ninth answers came 24 local receipts apart. The ninth required at least 103 extra residents on this instrument and at least 1,082 free payments. The same release attained both minima. A tenth answer is impossible with one surplus on this bond.

This extends the [two-reply measurement](../../energy/rest_pair/outlet_calibration/reciprocal_bonds/extended_pickup/clock/free_return/recurrence/README.md) under level-indexed repair v0.1. The final law remains open. Use the original nineteen occupied stations and the single spendable grant at N from the B sale. Permit other sites to hold one resident and allow any starting doors. After release no controller intervenes. N calls K. An exchange closes when K issues back after receiving the call and N receives that answer before calling K again. Other payments may intervene.

## 1 · A lower bound around both ends

For n completed exchanges put r = n − 1. Each end must pay the other at least n times. A door opens once per three issues, so each endpoint must issue at least 3r + 1 payments by the closing answer. N therefore completes at least r excursions from release. K completes at least r excursions after its first receipt. Here an excursion runs through the third return to its starting register. The [last-exit argument](../README.md#why-three-returns-expose-the-next-layer) applies at either end.

Write d(u) for the lesser of the two contact distances to the endpoints. Every site with d ≤ r must be visited, so it must have a resident. At a vacancy the walk stops before the required reply. This includes the case of K receiving a call it cannot answer. A collector in that set prevents the requested reading.

For a nonendpoint at depth d ≤ r let p count its neighbours at depth d − 1. By the end of the d-th excursion at a nearest endpoint the site has been reached. It therefore takes at least r − d full turns in subsequent excursions. Each of its three inputs pays at least r − d times. Each of its p closer neighbours takes at least r − d + 1 full turns by the same argument from **that neighbour’s** nearest endpoint. Each therefore pays the site at least once more. Every one of these arrivals must be spent by the closing reply at N. This gives a lower bound of **3(r − d) + p** issues at the site. Sum over sites and add the two endpoint bounds. This counts payments, regardless of how many of the required residents the apparatus already had.

## 2a · A construction attaining both bounds

Face N and K toward one another. At every other required site put the doors to closer neighbours first. This is possible in the given cyclic order because any nonempty subset of three doors is consecutive up to rotation. Contacts between two sites at equal depth are allowed.

The first exchange is immediate. Begin the next excursion at N just after this first reply. K's last door pointed to N, so paying back on that door again requires a full turn at K. The next three arrivals at N end with K. Indeed, the [overlapping triples](README.md) repeat at the launch register from its first receipt. N pays K on its third issue of the excursion. K’s next payment to N thus closes the next call.

On excursion j after the first reply, each previously visited site takes a full turn. This follows for the first excursion from the two initially facing doors and thereafter from the last-exit tree. A new site at depth j receives at most once from each closer neighbour before its first sideways or outward payment. To make such a payment would require another arrival, since the closer doors all come first. Consider the first proposed sideways or outward payment anywhere on this new layer. No such arrival is yet possible. Thus no edge can lead the unit beyond j on this excursion. For j ≤ r it cannot stop there either. Every older site sends once on each side and every new site sends exactly p times. This attains each individual lower bound. On this patch the nearest native collector, 33358365, has depth nine.

## 2b · Compare the signed answers

The [advance calculation](BOND_PLAN.md) gave all nine costs before acquisition. Count each endpoint from its release cut. Match every payment by door and ordinal and use the original two-book exchange reader. The transfer count ends at the closing reply. The last column runs the same experiment through final settlement.

| Replies | Required sites | Residents added | Extra door issues after K alignment | Transfers through reply | All free transfers |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 2 | 0 | 0 | 2 | 7 |
| 2 | 6 | 2 | 7 | 12 | 17 |
| 3 | 14 | 5 | 13 | 38 | 42 |
| 4 | 24 | 11 | 22 | 92 | 97 |
| 5 | 38 | 23 | 33 | 182 | 188 |
| 6 | 54 | 36 | 53 | 316 | 323 |
| 7 | 74 | 55 | 77 | 506 | 514 |
| 8 | 96 | 77 | 77 | 756 | 765 |
| 9 | 122 | 103 | 77 | 1,082 | 1,092 |

The two-reply books reproduce the earlier result. Every longer run contains all earlier minimum costs through their respective replies. At nine, the call credits at N are 0, 3, …, 24. K issues its replies on its credits 1, 4, …, 25. N receives them on its credits 1, 4, …, 25. The intervals in the two local books agree while the work in successive excursions grows. The two paid issues to align K, the additional resident funding and the door turns are apparatus costs. Park each turn’s delivery before release. Supply the unused outer doors at depths seven and eight at opening. The minimality statement covers occupied sites and subsequent free payments. It imposes no minimum on the cost of setting doors.

**Withhold a resident.** After setting the nine-reply instrument, park each extra resident in turn on a fresh copy. The first missing depth d allows d replies and prevents the next. In all 103 controls, counting K's answers at N identified that depth exactly. There were 2, 3, 6, 12, 13, 19, 22 and 26 cases at depths one through eight. The complete pair of release books had just 29 distinct patterns. One pattern left twelve possible locations. These are native contact layers in a supplied detector. The experiment gives no physical length scale or unique three-dimensional position.

The blank and withdrawal gave no free payments. A fresh deposit at B reproduced the original release books. The same lower bounds hold on all 576 directed comparisons from the [complete Levels 0 and 1 releases](../../energy/rest_pair/outlet_calibration/reciprocal_bonds/extended_pickup/clock/free_return/recurrence/spheres.json.gz) with a single admitted grant. Those openings keep their own doors.

Run `python -IBS bound.py` for the two-sided checks and `python -IB bond.py` for native acquisition at widths 11 and 13, both priorities and both independent service orders. The [signed books](bond.json.gz) have SHA-256 `528d173c1248b95cd4238e9143caff463e65e33235765082def9c3e8f5fa4fd1`. The bound applies to this isolated exchange. For the limits of transferring its period to other traffic see the [relay test](TRAFFIC.md).
