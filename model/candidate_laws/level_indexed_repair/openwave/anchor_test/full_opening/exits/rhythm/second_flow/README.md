# A second flow changes a stationary count ratio

**2a and 2b · OW-03/27.** Can a local clock comparison vary with a source while the payment pattern still repeats? Yes. On [opening 1744](../README.md), untouched worker 18 measures how often 11, 17 and 31 pay it. The ratio changes from **5:4:3** to **357:246:195** between two releases that require no further funding after loading. A repeated supply gives intermediate ratios. The periods themselves change. The reading concerns whole local blocks, with no assumption of constant elapsed time per payment.

[Same funding at different dates](FUEL.md) · [Forecast](PLAN.md) · [Native records](records.json.gz) · [Acquisition](acquire.py) · [Independent check](read.py)

## What to count

Settle complete Level 0, placement one, stock four. Start from blank or clear a grant at 34 then another at 37 (AB). Load 4,000 at 1 and 4,000 at 0 on its second new receipt. Once 0 is loaded, each of 3, 5 and 11 separately counts its receipts from 0. Every m such receipts admit k new grants there. Write $s=k/m$. On the prepaid control instead load those three workers once with 4,000 each when 0 is loaded. These are supplied laboratory operations. The intermediate settings are driven.

At 18 count receipts from 11, 17 and 31 as X, Y and Z. Start at the 200th receipt from 17 since launch. Between there and the receipt Y places later from 17, include the first and exclude the last. The [forecast](PLAN.md) fixes Y for this comparison. All three successive blocks have identical signed entries including contact names on each run.

| Supply | X | Y | Z | Issues at 18 per block |
|---|---:|---:|---:|---:|
| None | 5 | 4 | 3 | 12 |
| 1/7 | 506 | 385 | 294 | 1,185 |
| 2/7 | 557 | 406 | 315 | 1,278 |
| 3/7 | 608 | 427 | 336 | 1,371 |
| **1/2 withheld** | **181** | **125** | **99** | **405** |
| 4/7 | 357 | 246 | 195 | 798 |
| Prepaid | 357 | 246 | 195 | 798 |

Both preparations and both intake priorities give the table. Reverse traversal reproduces every page. This makes 28 releases with 28 traversal checks. A preliminary recurrence on the blank informed the other strengths. It omitted the half-strength trial. The table was fixed before native acquisition.

## Why the counts follow

Use a block returning all next doors and all balances except those of the workers paying from large reserves. For a driven block also return the counters modulo m. Let $T$ count direct payments from 0 to 11. Workers 0 and 1 each pay $T$ through each door while fully supplied. Write $q_v$ for the number paid through each door of worker $v$ divided by $T$. Returning the next door guarantees equal counts on all three of a worker's outgoing contacts. A worker returning to its original balance must spend exactly its receipts plus admissions. Hence

$$3q_v=\sum_{u\to v}q_u+s[v\in\{3,5,11\}],\qquad q_0=q_1=1.$$

The equation applies away from the two reserves. Collection pays nothing back. The checker verifies the exact solution $q_v=(a_v+s b_v)/91$ by substitution at every worker. It also checks a path from every interior worker to a fixed boundary. The difference between two solutions would equal its neighbour average. A positive maximum would propagate to a zero boundary, and the same applies to a negative minimum.

The coefficients at 11, 17 and 31 are $(65,51),(52,21),(39,21)$. So $7X+16Y=33Z$ and $T=7(Y-Z)$. At half strength 11 pays through each door **181 times per 182 payments from 0**. At $s=26/51$ the three added workers reach one full payout per opportunity. Above this, extrapolation would require more than a triple. On the observed saturated intervals fix those three boundary values to one as well. The same solution at $26/51$ satisfies every remaining balance and is unique. The prepaid comparison has this same limit.

The replay checks full payouts, door returns and three identical signed blocks across the 38 workers, beginning after 196 payments from the loaded 0 to 11. The recorded prefixes run through 2,520 such payments. The repeated supply can sustain a different count ratio. Merely increasing a reserve already paying in full cannot change any posting in the interval where both versions keep paying in full. This follows by induction on the payments.

## Hide the supply from 18

A retrospective test also removes the supplied Y. At 18 take entries 1,201 through 7,200 and find the shortest repeating length of at most 3,000. Count Y and Z over its first copy. Predict each worker's outgoing count **per door** as

$$n_v=a_v(Y-Z)/13+b_v(4Z-3Y)/21.$$

For each observer predict a block of $3n_v$ issues plus $n_u$ receipts from each payer $u$. Start independently at entry 1,201 on that observer's own release book. All 38 predicted blocks repeat twice with those exact counts in all 28 releases. Equal entry indices do not name a simultaneous event.

**What the counts miss.** In the saturated block at 18 count adjacent receipts from 17 and 31 in either order, including the join to the next copy. The 4/7 supply gives 126 on the blank and 128 on AB. Prepayment gives 127 and 123 respectively. Both priorities agree. One-position frequencies coincide while a two-position test distinguishes the preparations. These clocks still admit nonuniform durations within a block. A proper-time ratio, gravitational origin of the change and rest frequency remain open.

Run `python3 -IBS read.py` here. With native dependencies, `python3 -IB acquire.py` reproduces the archive and compares both traversal orders.
