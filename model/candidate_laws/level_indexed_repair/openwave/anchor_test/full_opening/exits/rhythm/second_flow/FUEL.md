# A source amount and a payment rate give different readings

**2a and 2b · OW-03/27.** On the [second flow at 1744](README.md), match the **same two direct payments** on the books of 11 and 18. The count ratio between them responds to *when* the laboratory pays. The totals through clearance depend only on the amounts at the five chosen workers and the original preparation. Each gives a separate prediction for another observer.

[Plan](FUEL_PLAN.md) · [Full signed records](fuel.json.gz) · [Acquire](acquire_fuel.py) · [Check](fuel.py)

## Match the clocks

Use all 28 releases in the plan with the original 4,000 each at 1 and 0. Continue to clearance after the final funding opportunity. Let Q be the total extra at **each** of 3, 5 and 11. On fresh copies give all three amounts together with the original loading of 0, or give all five amounts at launch. Preserve the prepared grants and their separate clearance before launch. Reverse traversal reproduces the signed books for all 84 releases.

Count after launch. Compare the 200th issue from 11 to 18 with the issue X places later on that same contact. Use the matching receipts at 18. Include the first event and exclude the last. Count **receipts at 11 / issues at 18**. With the original timing, one block gives $T+2(X+Y+Z)/3$ at 11 because 0 supplies T and 14 and 18 each supply $(X+Y+Z)/3$. At 18 it gives $X+Y+Z$. These are predictions from the [payer counts](README.md#hide-the-supply-from-18). Neither the order of service between contacts nor a simultaneous start is required to read them.

| Supply | Q | X | Original, between marks | Q with 0, blank | All at launch, blank | Whole purchase, blank |
|---|---:|---:|---:|---:|---:|---:|
| None | 0 | 5 | 15/12 | 15/12 | 15/12 | 9998/7997 |
| 1/7 | 360 | 506 | 1427/1185 | 1264/1134 | 1266/1134 | 11360/9179 |
| 2/7 | 720 | 557 | 1489/1278 | 1387/1246 | 1388/1244 | 12719/10359 |
| 3/7 | 1080 | 608 | 1551/1371 | 1514/1360 | 1514/1358 | 14078/11537 |
| 1/2 | 1260 | 181 | 452/405 | 450/405 | 451/404 | 14759/12129 |
| 4/7 | 1440 | 357 | 889/798 | 889/798 | 889/798 | 15440/12719 |
| Prepaid | 4000 | 357 | 889/798 | 889/798 | 889/798 | 25111/21110 |

Both priorities and both preparations give the original column. On AB the whole purchase adds one issue at 18 in the first and fourth rows only. At half strength the AB comparison gives 451/405 with Q at 0's loading and 450/403 with all at launch. Both early admissions give **181** payments from 0 to 11 between the marks against **182** originally. Early windows need not themselves be whole repeats.

The [order theorem](../../../../../charge/coverage/all_sites/README.md) carries the final counts across legal payment orders. An earlier admission can leave the extra units unused until their original date, so the earlier start permits the original sequence. The checker also compares every directed total on these three schedules. The native alternation matters for intermediate counts. In a **counterfactual** serial order, pay up to six units at 11 alone on each visit, with everyone else still capped at three. On the all-at-launch half-strength case the same two transfers give **273/273** on both preparations. This is a control on extending the theorem to intermediate counts, outside the registered service.

**A rank control.** On each complete repeat the three payer counts at 18 obey $7X+16Y=33Z$. On full clearances they can have rank three. On the blank with Q equal to 0, 360, 720 the three rows are (3332,2666,1999), (3906,2993,2280) and (4479,3320,2560). Their determinant is 345247. Doors may finish partway through a triple. This test of the counting window does not establish a third independent source or duration.

## Recover the amount without the payment schedule

On this chart let C be the total receipts of 11 and D the total issues of 18 after all funds clear. With the same two 4,000 loads, any nonnegative integer Q at each added worker gives

$$|C-10000-34Q/9|\le2389/180,\qquad |D-8000-59Q/18|\le26381/2160.$$

Either worker can thus estimate Q within four units without assuming any stationarity. A fixed preparation and amount support more than one intermediate clock reading.

To prove the bounds, weight each station by $w_v$, with collection weight zero. For target i solve $3w_v-\sum_{v\to u}w_u=3[v=i]$. The checker verifies both solutions over the rationals. Weight the local balance of issues minus receipts by w and sum. Each complete triple at v contributes $3[v=i]$. Per issue the predicted weight is $[v=i]$. The last one or two doors differ from that prediction by at most the largest deviation of a neighbour weight from its three-door mean. For two doors the deviation is the negative of that of the missing third. Summing these bounds gives the displayed errors. At 11 subtract Q to convert its issues to receipts. No comparison gives a duration at clearance.

Run `python3 -IBS fuel.py` here. With native dependencies, `python3 -IB acquire_fuel.py` regenerates the archive in memory and checks all three schedules, including the original prefixes.
