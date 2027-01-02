# Can the same reports predict a payment and a clock reading?

**2a and 2b · level-indexed repair v0.1 · bounded Level 202 · q97 · seed 1477.** A report from 112 predicted the next payer at 75 in all six tests on B and C. It missed one of the proposed duration ratios. Even with the whole order available, any two of three proposed clocks can be regular, but all three cannot. The [clock bounds](PERIODS.md) quantify the discrepancy. Proper time, the geometry and the final law remain open.

## One bit about an earlier receipt

Run the [moved purchase](ANSWER.md) at ordinary priority after 18's receipt 57. On each opening A, B and C start with seven units per buyer. Move one from 46 to 14. Add one at 50 and one at the buyer in the table. Grant two at 233 upon its fifth receipt, before its next service. Brackets give lifetime receipt numbers. The [plan](ORDER_PLAN.md) specifies the tests. A suggested the predictions. B has earlier payment books and new registrations. C adds new payment books. We specified the payer prediction after starting the replay and before inspecting the new results.

Read the last credit of 75 registered at 112[33]. If it reaches 83, predict payment from **48** at 75[91] and duration ratio **35/8** at 54. Otherwise predict **54** and **36/8**. At 75[90] the report about 112 already reaches at least 33. At 81[49] it reaches 34. At 54[79] the report about 75 reaches 90.

| Opening | Buyer | 75 at 112[33] | 112 at 75[90] | Payer at 75[91] | Later intake at 81 | Ratio under directed delays |
|---|---:|---:|---:|---:|---|---:|
| A and C | 12 | 83 | 36 | 48 | 51 from 54 and 112 | 35/8 |
| A and C | 25 | 81 | 35 | 54 | 51 from 54 and 112 | 36/8 |
| A and C | 27 | 83 | 36 | 48 | 51 from 54 and 112 | 35/8 |
| B | 12 | 81 | 35 | 54 | 52 from 108 and 112 | 35/8 |
| B | 25 | 81 | 35 | 54 | 51 from 54 and 112 | 36/8 |
| B | 27 | 83 | 36 | 48 | 51 from 54 and 112 | 35/8 |

On B with 12, 81 has no close at 51. The prediction of a payer at 75 still works. The timing prediction at 54 fails, as does the proposed transfer to 81. Of the six tests, a constant payer would get three. Within these nine purchases, 75 could also distinguish the payer retrospectively by testing its own mark for 112 against 36.

We compare separate registrations with identical signed books. The release tells 75 which credit of 112 has reached it. Reading the content at 112[33] requires comparing books or forwarding that bit. These tests establish a finite relation on the listed purchases. The six cases share preparation choices.

**A wider control fails.** In the [wider replay](CHAINS.md), on the 31 earlier qualifying purchases from the two A menus in [the peer comparison](PEER.md), reconstruct the report from the signed order. This set includes the three A purchases above. A report of 81 predicts the right payer on 11 of 11. A report of 83 predicts the right payer on only 5 of 20. The combined 16 of 31 loses to always choosing 54 (26 of 31). The ratio score is 20 of 31 against a best constant of 18. With extra buyers 12 and 25 the report is 83, yet 75 receives from 54 and the ratio stays 36/8 even under signed width adjustments. The local test at 75 against 36 gives only 12 of 31. None of these rules transfers exactly across the menu.

## What escapes three observers?

For each stop include the entry itself, earlier local entries and recursively the history through each matching issue. Match by ordinal on each directed contact. Retain the signed entries of 54, 75 and 81. For each such entry also retain the three prefix lengths in its past. These lengths specify the whole order restricted to the three homes, including paths through other homes. Check the native marks on 54–75 and 54–81 as well.

At each of 54[79], 75[90] and 81[51] these views coincide across all three buyers within A. They also coincide within C. On B even the views at 54[79] distinguish the purchases. The comparison excludes registration with 112, the grant list and other homes' signed entries. It says nothing about a clock with additional records.

At 54 call the spans from 55 to 63 and from 55 to 79 $E$ and $T$. Apply [the matched payment test](PEER.md) within each purchase. Keep the first-service matches in the past of 54[79] and remove every timing equation touching 81 or 112. Timing 54 does not require the marks of 112. Transferring $T$ to the span from 81[34] to 81[51] also requires equal delays for the two matched deliveries from 54. All nine have the first match. Eight have both.

On A and C a deterministic estimate of $T/E$ from any one of the restricted views has worst absolute error at least **1/16** against the directed values. The same input requires 35/8 and 36/8. Their midpoint attains the bound. The same obstruction applies to predicting the payer from the view at 75[90]. A bit distinguishing the two outcomes suffices there.

## A correction that can be read before the second launch

This is a further analysis of the nine books. On each first-service match from $u$ to $v$ allow a positive base delay $p_{uv}$ and signed adjustments for the intake at each end. A kind $k$ can specify width, width and last payer, or the whole ordered payer list. Write the adjustments as $a_u(k)$ for sending and $b_v(l)$ for receiving. Keep the total delay positive. Settings may differ between purchases.

Subtract $b$ at each endpoint from its date. The new delay is $p_{uv}+h_u(k)$ where $h=a+b$. All the endpoints used at 54 below receive from 75 alone on A and C. Their differences survive the subtraction. We test $8T-nE$ directly for $n=35$ or $36$. This avoids a choice of reference price.

| Adjustment | Purchases fixing the directed ratio |
|---|---|
| Width | All six on A and C |
| Width and last payer | Buyers 25 and 27 on A and C |
| Full list | Buyer 25 on A and C |

With full lists let $[i,j]_u$ denote the interval at $u$ and set $D=[71,74]_{54}-[68,71]_{54}$. For buyer **27** on A and C the payment equations imply

$$
T=\frac{35}{8}E+D,\qquad
D=[153,154]_7-[150,151]_7=h_0(3,7)-h_0(5,7).
$$

The echoes run from 7[150] through 0[216] to 7[151] and from 7[153] through 0[219] to 7[154]. Each launch follows 16 alone and each return receives from 0 alone. The common contact prices and endpoint corrections cancel. The two paired receipts at 0 end in 7 but have different first payers.

To verify the first identity and the equality to the local difference, [the replay](order.py) sums costs along a spanning forest and eliminates all closed path equations over the rationals. The residuals of $8T-35E-8D$ and $D-h_0(3,7)+h_0(5,7)$ vanish. The residual of $D$ alone is nonzero. An equal-delay assignment extends to the strict order. A small change along a free direction preserves the order and positive prices. The records therefore allow different corrections. This inference uses the past through 79. Only the three readings needed to evaluate $D$ are already over by 74.

For buyer **25** on A and C the same calculation forces $D=0$ and $8T=36E$. Thus even with full lists the identical views would have to yield two different values of **$(T-D)/E$**. Its sharp worst error is again 1/16 on these two purchases. For buyer **12** on A and C, $D=0$ but this corrected ratio remains free. An independent clock at 54 could test these predictions. No clock rate was measured here.

## Where the error bound holds

On A and C the [longest payment counts](CHAINS.md) from the purchase boundary, relative to 54[55], are 16, 28, 36, 44 and 58 at 63, 68, 71, 74 and 77. The next two readings are 68 and 70 with buyers 12 or 27, and 70 and 72 with 25. The two extra handoffs occur between 77 and 78. The same values are possible with equal contact delays in units of one handoff. Thus the lower bound of 1/16 applies in any family containing this assignment. The bound is sharp for the corrected ratio on 25 and 27 under the full list model.

The [further test](launch.py) separately allows a signed adjustment per receiver and number of later receipts in the intake, or per sender and ordinal of the issue after the close. In either extension the corrected ratio is free on all six purchases. With the receiving adjustment the uncorrected 36/8 still holds for buyer 25. With the ordinal adjustment none of the six uncorrected ratios is fixed. The wider families need their own error analysis.

## Replay

Run **python -IBS chains.py** for the [48 purchases and the calibration controls](CHAINS.md). Run **python -IBS order.py** in this directory for the books, reports, payment equations and clock bounds. With the native dependencies run **python -IB order_native.py** to repeat the four pairs in both traversal orders. The [archive](order.json.gz) holds the new C books and the registrations. Its uncompressed SHA-256 is `e74d62600d92afddaa5103321c60bee7adbcd879b38f5129ba282c19b886f11c`. The replay compares A and B against the earlier archives and checks every report against the matched payment history after the cut, allowing for marks inherited from the opening.
