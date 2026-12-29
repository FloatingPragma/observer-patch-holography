# What does the work ruler read while the signal is still moving?

Sender A (…364100) recorded a departure and return between consecutive receipts. The route crossed each of W's three surveyed edges twice. Pricing those edges **during** the signal gave 4.85197 to 4.87336 units of surveyed path across the four preparations. On wide-collar date 12, the earlier post-report survey would have assigned 4.89046. The survey during that flight measured 4.86054.

| Collar and date at Z | A’s launch | A’s receipt interval | Transfers in interval | Original post-report price | Immediately before launch | During flight and after clearance |
|---|---:|---:|---:|---:|---:|---:|
| 3, (1,1) | 35 | 59–60 | 6 | 4.860556 | 4.843354 | **4.864836** |
| 3, (1,2) | 31 | 60–61 | 8 | 4.851949 | 4.839073 | **4.851972** |
| 5, (1,1) | 29 | 53–54 | 20 | 4.869117 | 4.877666 | **4.873363** |
| 5, (1,2) | 31 | 63–64 | 6 | 4.890463 | 4.869094 | **4.860544** |

### How the observers measured it

The original prices selected these four held excursions from the [192-launch trains](../excursions.py). Replay Z's report and all prior grants at A. Record the quiet preparation immediately before launch and the settled one after the flight. Within the selected receipt interval, pause a copy of the ordinary service after **every paid transfer**, including entry and exit. At each of the 44 cuts one unit can still pay onward. Its location agrees with the receiver of the last signed transfer. The remaining unassayed flight reproduces the exact suffix of the held chain.

On independent copies of each cut, give 96 grants to W, A, B and C in turn. On a fifth copy, allow the original signal to finish without adding grants. Each work reading subtracts that control's issues from those in the corresponding surveyed book. The [reader](read.py) matches each working issue with the reciprocal door and payload, includes drain issues in the work count, and verifies every marginal directed-door count against the post-flight survey. The underlying signal remains unperturbed on the comparison copy.

Let $H_{ij}$ be the additional issues at $i$ upon funding $j$, divided by 288. The squared bilateral work distance is $H_{ii}+H_{jj}-H_{ij}-H_{ji}$. The three in-flight squared W-edge lengths, in units of $1/288$, are (189,190,189), (188,189,188), (191,188,191) and (190,188,189) in table order. Summing twice their square roots gives the last column. Every cut in the same excursion gave the same counts. The price before this particular launch differed in all four cases. This test keeps the original selection fixed; other held paths have not been repriced at their own cuts.

### Why the control works

From a cut $x$, let $u$ be the legal payments that settle the original signal and $v$ the payments that settle a 96-grant deposit made afterwards. If the deposit arrives at $x$, the same sequence $u$ is still legal because the extra stock can be left unused. Following it by $v$ gives a complete legal settlement.

For this cyclic-door rule, any two complete legal settlements from the same stock and hands have identical site payment totals. Otherwise, at the first payment that would exceed the other settlement's total at some site, that site has already made all its own payments in the other settlement and received at most as much from every other site. It cannot exceed the terminal reserve of one, which contradicts its eligibility to pay. Exchanging the two settlements proves equality. Each site's fixed door order then fixes every door count. Subtracting $u$ therefore leaves exactly the marginal response of the deposit after free settlement. This argument concerns totals; the two word sequences can order their receipts differently. [Finite funding and settlement theorem](../../ow26_closure/retained_source/shell_balance/Balance.lean#L122) · [Official service](../../../../../service.c#L76) · [Independent settlement check](../../../../../engine.py#L66)

The last column is a conditional **lower bound on path length per one recorded A interval**, if an effective description prices each traversed W edge by this work ruler and gives all other traversals nonnegative lengths. Equivalently its speed somewhere in that interval must reach at least this average lower bound if the description supplies a duration and a speed. Eight- and twenty-transfer excursions include additional unpriced traversals. A receipt interval has no measured SI duration here, and no identification of a paid edge with a proper length or a light ray has been made.

Run `python3 -ISB read.py` for the [complete signed surveys](books.json.gz) or `python3 -IB acquire.py` in the simulator environment for native reacquisition.
