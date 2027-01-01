# A forecast from H's earlier clock readings

**2a and 2b · Same releases as the [phase experiment](README.md), default priorities.** By direct receipt 96, H can predict which subsequent payment from P will first show the operation, the next 64 dates from P under either choice and what P will save on a separate job. H is given the branch shape, both candidate reply words, B’s initial lead of two over A and both grant programs. With these inputs H can work without the preparation label or P’s individual branch counts.

[Replay in the Collider](https://ldc.floatingpragma.ai/?view=openwave&experiment=phase-job) · OW-02 and OW-03

[Purchase plan](PRICE_PLAN.md) · [Native purchases](prices.py) · [Job books](prices.json.gz) · [Prediction and independent replay](bench.py)

## Where the signal first arrives

Write $r_j$ for P's receipt count carried to H on the $j$th direct payment. P issues once per branch per group and hears once from H. Thus $r_{j+1}-r_j-1$ counts A and B replies together. H reads two eight-entry strips, at $j=16$ through 23 and $j=88$ through 95.

* At the first comparison B leads A by two. Try both [orientation words](../COUNTS.md#eight-exchanges). Adding a copy displaced by two gives 02011011 or 01102011 on these dates. The observed sum selects the orientation.
* A is unchanged. At the second comparison subtract A’s word. Its eight rotations are distinct. The remaining B word gives its lead $b$ modulo eight. This can leave the preparation uncertain. Z and S both give $b=7$.

At the 96th return B has already issued. To calculate the next response keep the near and outer unpaid surpluses and their two ready doors, with zero pointing inwards. The [reader](bench.py) obtains one eight-position table by driving a bare branch with one payment per group for two cycles, retaining the second. Use its position $b$. At orientation two the first circuit can end with a payment still to spend at the outer station. The repeated circuit includes this payment.

The pulse adds two near B. The control also adds two outside B. For each following group P pays once while the outer station issues up to three available units. The near station spends up to three, including the new receipts. Count its reply to P and carry any outward payment forward. This calculates when the two schedules first change the date that H receives. The result measures how quickly the difference becomes visible. It includes waiting for a door to turn.

| First different direct payment at H | 99 | 100 | 101 | 102 |
|---|---:|---:|---:|---:|
| Matched comparisons | 8 | 4 | 16 | 12 |

All 40 first differences and **5,120 dates** at contacts 97–160 agree. On T with the first orientation P’s payment 102 carries date 180 with the pulse and 181 with the hold. Orientation two gives the first difference at 100. These predictions were derived after inspecting the two arrival histories and are exact replay tests.

## What P pays

Use disposable copies just after H's completed triples 112 through 119. The [earlier purchase](../purchase/README.md) now takes place at P. Stop both buyers, clear A and B, and have P issue 1,026 payments with refunds held. Replenish by one unit only when necessary. Compare the blank with adding four units at each outer station before a second clearance. On a third copy add four at each near station instead. Check each ordinary prefix against the original before making the purchase.

For cut $j$, define $f(j)$ as the number of ones in four entries of the repeating 10100100 starting at zero-based index $j$, minus one. The [four-unit price rule](../purchase/README.md) gives the outside saving

$$w_j=f(j)+f(j+b+2t),$$

where $t=1$ for the pulse and 0 for the control. The near control saves two additional units and ends at the same branch doors. H can also test the price against an independently recorded difference in P’s dates. Set $i=j+1$ on orientation one and $i=j+4$ on orientation two. This aligns the two reply words. Then $r_{i+4}-r_i=6+w_j$. The comparison runs across copies. No uninterrupted worker learns its future price on its own clock.

All **640 savings** and corresponding date differences match. The mean saving is one in every block. Their fluctuations distinguish the preparations.

| Pulse on | Zero saved | One saved | Two saved | Period of agreement $[w_j\ne1]$ |
|---|---:|---:|---:|---:|
| L | 0 | 8 | 0 | 1 |
| R | 3 | 2 | 3 | 4 |
| T | 4 | 0 | 4 | 1 |
| S | 1 | 6 | 1 | 4 |

A mixture of one third L and two thirds R would save one unit half the time. T never does. This cost comparison independently exposes the failure of that mixture. Each branch sign reverses after four groups, so their agreement repeats twice in one eight-group circuit whenever it varies here. The reader checks the least period for all cases. These are collective harmonics of a driven return process. The work counts measure the cost of a specified job, with no identification as rest energy or energy per unit frequency.

Run `python3 -IBS bench.py` here. Run `python3 -IB prices.py` with NumPy and a C compiler to repeat the purchases.
