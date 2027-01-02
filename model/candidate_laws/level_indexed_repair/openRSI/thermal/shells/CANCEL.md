# Why a second purchase changes the clock test

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** Observer 8 receives 287 payments with two units at 3 and the other 1038 at 10. Without resetting, buying 102 at 3 and 938 at 10 brings **325** more. Buying 104 and 936 instead brings **324**. This checks [the prediction](CANCEL_PLAN.md) at [6ba7e5b905](https://github.com/FloatingPragma/observer-patch-holography/commit/6ba7e5b905907829dd19fcfe3f12e5b08f26e5aa). Each priority, both worker traversals and the two purchase orders agree on the combined counts.

[Native records](cancel.json.gz) · [Acquisition](acquire_early.py) · [Exact replay](cancel.py) · [First purchase](EARLY.md) · [Clock marks](SMALL.md)

## What fails after just one purchase

At the same command, shift and route zero, thresholds 113 and 118, use only stations receiving no external grants. Keep both priorities separate. These are counts of receipts on each observer's own book. This consequence was found **after** the [first forecast](EARLY_PLAN.md).

| X at 3 | 40 | 8 | 23 | 19 |
|---|---:|---:|---:|---:|
| 2 | 216 | 287 | 647 | 96 |
| 4 | 216 | 288 | 647 | 96 |
| 5 | 216 | 288 | 646 | 96 |
| 7 | 216 | 289 | 646 | 97 |

Take **any positive strictly increasing function of own count at each station**, fixed across purchases. Apply it to the corresponding column and square. Subtract successive rows. The first column stays positive on the first row and gives zero differences. The differences have successive nonzero pivots at 8, 23 and 19, with zeros to the right. Thus the first three rows and columns have rank three, all four have rank four. Including the donors, the replay checks a triangular minor of size six in the same way.

Under the [stationary band assumptions](BEARINGS.md#who-measures-what) the squared duration is

```math
T_{Xi}^2=D_X^2\left(1-\frac{2M_X}{r_i}-\lambda_X r_i^2\right).
```

This has rank at most **two** at fixed radii and fixed cosmological term, at most **three** even if that term changes. The counts exclude both exact interpretations on the indicated rows. Three purchases and three observers already suffice in the first case. The contradiction uses exact equalities. There is no uniform error tolerance for unrestricted strictly increasing functions that can make their steps arbitrarily small.

## What the two purchases establish

Clear after each purchase and keep each signed book. Give 3 the amounts X and Y and give 10 each remainder of 1040. The following holds for X from 0 through 7, for both totals below and in both orders. There are 64 pairs counting both priorities.

| X + Y | 19 | 8 | 21 | 38 | 23 | 10 | 3 | 40 | Net debit / issues at 3 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 104 | 204 | 612 | 387 | 549 | 1260 | 835 | 1141 | 420 | 104/1245 |
| 106 | 204 | 611 | 386 | 548 | 1259 | 835 | 1140 | 420 | 106/1246 |

The first row restores every opening door. The second leaves exactly the final door positions of a single purchase with X equal to 2. Observer 3 measures the last column by subtracting receipts from issues and dividing by issues. The two endpoint counts alone miss this difference. Neither net fraction has yet been identified with active gravitational mass.

## Deriving a count corrected for partial turns

Put $P_{vu}=1/3$ on each working door from u to v and zero otherwise. Collection has no return. Every site has a path to collection, so a sufficiently high power of P has every column sum strictly below one. Thus $I-P$ is invertible.

Each observer records its receipts n, grant g and $q=n+g$ issues over a cleared exposure. Let e at a receiver be the sum over incoming doors of the actual number of payments through that door minus one third of the payer's issues. Complete turns cancel. Each sender can report its contribution using its opening door and the remainder of its issue count modulo three. Then

```math
n=P(n+g)+e,\qquad \widehat n=n-(I-P)^{-1}e=(I-P)^{-1}Pg .
```

This identity uses the [partial turns](../CENTRAL.md) in the shared books. The correction can require reports from other stations. It is additive under concatenation. For a single purchase the replay checks the linear equations for every component of the [table](SMALL.md#which-records-and-dates). In particular

```math
\widehat n_{19}=96+12X/104,\qquad \widehat n_{40}=216-12X/104 .
```

When the two purchases total 104 at 3 the corrected totals equal the measured totals. To see why, the proposed total issues are multiples of three at every station and balance all incoming payments. A legal service cannot exceed a balancing vector. At the first proposed excess the payer would already have used every unit available from its grants and the allowed issues elsewhere. If clearance came strictly earlier, every unused issue would have to go to another worker with unused issues, by subtracting the two balances and summing. Following the last unused issue at each such worker would give a cycle. The last doors of full turns have no such cycle here, as checked in the replay. This proves exact restoration. The same argument applies to any nonnegative whole-turn solution at this opening.

The correction preserves the earlier eleven purchases and removes the rank obstruction. It supplies a candidate for the **squared** duration divided by a fixed gain squared, without implying additivity of its square root across purchases. The [two-mark fit](SMALL.md) addresses posting order. A [separate one-unit experiment](HIDDEN.md) limits what can be calculated locally before a further exchange.

Run **python3 -IBS cancel.py** here. To compare a fresh acquisition byte for byte run **python3 -B acquire_early.py --cancel** with the law's native dependencies.
