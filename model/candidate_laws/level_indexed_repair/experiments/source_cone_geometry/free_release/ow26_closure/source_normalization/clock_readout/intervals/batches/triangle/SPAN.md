# Can one report difference predict both a bill and a clock bound?

**2a and 2b · level-indexed repair v0.1 · bounded Level 202.** Keep all 15 openings and the [uninterrupted W batch](README.md). Register 8 with C. At the supplied end let $n$ count C's receipts since formation. At 8 let $z_i$ be the latest C credit on receipt $i$. Use $s=z_{16}-z_9$. This needs neither the opening mark of the batch nor a common origin.

I selected these readings on the signed histories. Among the 120 fixed pairs of receipts at 8, only this difference together with $n$ should recover both the separate three-job bill and the [sharp clock bound](BOUNDS.md) for 27, 101 and W. The only ties left in future directed payments should occur at $(n,s)=(9,4)$ and $(10,3)$. In those cases ask one more question at 8. Is $z_{16}-z_{13}=3$? An exact comparison matters. A one-credit error could change the decision.

## New test

Grant one unit each at 2 and C together. Count issues at 2, 4 and C during this clearance. Without resetting, give **five units together at 25**. Record all directed payments on both releases. Repeat at widths 14 and 16 with traversal reversed for the second. The three earlier registrations and their first purchases at 2 and C are controls. The other registrations and all second purchases are new. The table gives predictions using the [calibration](../../../read.py) and the [first forecast method](predict.py). In the bound column a dash means a constant fit, otherwise the number is $d$ in the root table.

| $n$ | $s$ | Extra answer | Bill | Bound | Issues at 2, 4, C | First total | Next total |
|---:|---:|:---:|---:|---:|---|---:|---:|
| 8 | 3 | | 5 | 15 | 2, 0, 3 | 23 | 84 |
| 8 | 5 | | 5 | — | 4, 0, 4 | 35 | 80 |
| 8 | 6 | | 6 | — | 1, 3, 2 | 27 | 90 |
| 8 | 8 | | 5 | — | 4, 1, 3 | 29 | 90 |
| 9 | 3 | | 4 | — | 4, 1, 2 | 29 | 99 |
| 9 | 4 | No | 4 | — | 2, 0, 2 | 23 | 125 |
| 9 | 4 | Yes | 4 | — | 4, 0, 3 | 33 | 119 |
| 9 | 6 | | 5 | — | 2, 3, 2 | 27 | 98 |
| 10 | 2 | | 4 | 15 | 2, 2, 1 | 21 | 89 |
| 10 | 3 | No | 4 | 15 | 3, 1, 2 | 27 | 85 |
| 10 | 3 | Yes | 4 | 15 | 4, 0, 2 | 29 | 105 |
| 10 | 6 | | 3 | 14 | 1, 0, 2 | 25 | 120 |
| 10 | 7 | | 3 | 13 | 1, 2, 1 | 25 | 120 |
| 11 | 6 | | 3 | 15 | 1, 0, 1 | 19 | 120 |
| 11 | 7 | | 3 | 13 | 1, 2, 1 | 25 | 120 |

The 15 histories should give exactly 14 different future payment responses. Among single grants and unordered pairs with repetition on the 82 sites active on at least one opening, only the joint grant at 2 and C should distinguish all 14 by directed multiplicities. No two fixed local issue totals on that purchase should suffice. Direct ABC and the fully donor-paid ABC should agree on every later directed count for the same subsequent grants despite their different earlier readings. The claim concerns ordinary payments. No identification of proper time, geometry, mass or the final law follows.
