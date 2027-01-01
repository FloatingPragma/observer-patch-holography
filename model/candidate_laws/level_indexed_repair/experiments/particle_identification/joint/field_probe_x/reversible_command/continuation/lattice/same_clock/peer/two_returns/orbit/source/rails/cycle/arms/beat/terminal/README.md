# One extra date tells P which route pays

**2a and 2b · Level 2 and bounded Level 202.** Two installations give P and H identical payment records and mutual credit reports through settlement. Both pay the same amount to H if every station can finish. Yet **only one needs the far end of C to deliver a payment**. P can tell which by reading the middle station’s date on one receipt from H. No grants enter the branches after opening.

[Native reports and bills](terminal.json.gz) · [Acquisition](acquire.py) · [Independent replay](check.py)

## A prediction P can check

Use the [eleven stations](../README.md). P and H each have 1,024 extra units. P has branches A and B. H has a long branch C1–M–C3 and a short branch D1–D2. M is C2. Vary which door at M reaches C3. Both choices have the same frequencies, eight replies per 21 H purchases on C and three per eight on D.

Register P with M instead of H. On a separate copy register P with D2. Verify every ordinary word against the original release through settlement. P gets one date channel per run.

P notes which of A and B reply in each of its first eight groups. If B replies in group three, put $t=4$, otherwise $t=5$. On the $(t+5)$th receipt from H, read the latest M credit. **This is the only M date the forecast uses.** It is 4 or 1. On all eight pairs every earlier M report and P’s ordinary record through this receipt agree between the two choices. This is the first distinguishing M report at P.

| $t$ | M credit | Gap $g$ between the first two new M reports | Cuts where enabling C3 saves a grant | Cuts where enabling D2 saves a grant |
|---:|---:|---:|---|---|
| 4 | 4 | 5 | None | None |
| 4 | 1 | 6 | None | None |
| 5 | 4 | 5 | None | 4 modulo 8 |
| 5 | 1 | 7 | 9 modulo 21 | 4 modulo 8 |

The last two rows agree on **both complete P and H payment words, both original mutual credit histories and the separate P–D2 reports** in all four placement and priority comparisons.

## Why the extra date matters

Take the last two rows. Number groups by P’s payments to H. In groups 4, 6 and 9, C1 pays M. In one installation M pays C1, C3, then an exit on its first three issues, with C3 paying back in between. M's fourth receipt comes from C1 in group 9. H carries M’s credit 4 to P in group 10.

In the other installation M pays C1, an exit, then C3. Credit 4 now comes from C3 in group 10. C1's payment to H in that group has already left. It takes until group 12 for P to learn the new date. In group 10 P still sees 1.

Stop just after H receives its intake in group 9, before H issues again. In the second installation a unit at M can follow **M → C3 → M → C1 → H**. With C3 held it stays there. In the first installation it can already follow M → C1 → H. This accounts for equal income with free clearance and unequal income with C3 held. The unit starts at M in both cases. The comparison measures the value of allowing a detour. On the other orientation C1 pays an exit after paying M, blocking that extra H return.

## Predicting later trips and payments

Use groups **169 through 336**, one joint cycle. A new date at P identifies the numbered receipt at the remote station. Match the P credit delivered to that receipt to P’s original issue. This measures both ends of each trip. The following slots follow by advancing the [door cycles](../check.py) from their inward start. Each remote station pays back on its first receipt and every third receipt after that.

| Station | Launch at P | Arrival at P | Remote credit |
|---|---:|---:|---:|
| D2 | $t-2$ | $t$ | 1 |
| M | $t-2$ | $t$ | 1 |
| M | $t+3$ | $t+g$ | 4 |
| M | $t+11$ | $t+13$ | 7 |

Repeat D2 every eight groups adding three to the credit. Repeat M every 21 adding nine. Count one H receipt per group from launch to arrival inclusive. Add the A and B replies, repeating their first eight groups, counting only those before H in the arrival group. The checks include absence of new dates between predicted arrivals. All **384 M trips** take the predicted three to nine receipts and all **336 D2 trips** take five. These durations include local ordering and waiting.

Separately, stop copies just after H’s intake of P payment $j$. Hold P and H. Allow C and D to spend their remaining grants with neither terminal, either one, or both enabled. Then freeze replies and give H one new unit only when necessary to pay each of 1,026 jobs. With $n=j-1$ previous triples and both terminals enabled the [path count](../locate/README.md#why-a-terminal-unit-gains-exactly-one-payment-per-cycle) gives the fresh units needed,

$$
2+3n-j-\lceil8n/21\rceil-\lceil3n/8\rceil.
$$

Add one for each disabled terminal on the dates in the first table. At $j=324$ in the last row the four bills are **403, 402, 402 and 401**. The preceding row gives 402, 402, 401 and 401. All 10,752 bills match across 16 installations and 168 cuts, reusing histories.

This is an extra timing measurement with a classical explanation. The two periods alone leave different work predictions. Switching the reported clock distinguishes the alternatives. The continuing oscillations require H's purchases. The stopped measurements establish finite available work, leaving undriven frequency, excitation energy and proper time open.

Run `python3 -IBS check.py` for independent replay and `python3 -IBu acquire.py` with the native dependencies to regenerate and compare both traversal orders.
