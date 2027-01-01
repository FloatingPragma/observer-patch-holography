# Three entrances predict a change at observer 0

**2a and 2b · [Unweighted replay](free.py) · [Original release](../../../experiments/tidal_shape/reply_area/three/README.md) · [Outside balances](../../../experiments/tidal_shape/reply_area/three/closure/README.md)**

The [inlet classification](INLETS.md) gives the distribution of last reports. Here we also predict where specific changes occur on the inlet book.

Use the twelve positions on the two registered trees. Observer 0 is at position 6. On the original drive, position 7 marks each entrance from the feeder. Compare the twelve last numbered issues immediately before each entrance.

* On Level 2, whenever 6 last paid 7, **three entrances later** 6 last paid the collector and the other eleven last doors are unchanged.
* On bounded Level 202 the same prediction starts when 6 last paid 3, which is Y.

Three is a count on the inlet book. Neither the time between entrances nor independent clocks for unchanged books enter the result.

## What one free release samples

The feeder has only its opening funds. Use the registered discard of 512 entrances, followed by one complete circuit. All four original books, covering both placements and both priorities, give 12,110 different patterns, then the first one again. Each entrance is counted once. No choice of frequencies across openings is needed.

Write $C_v$ for how often 6 last paid $v$ less how often 6 used its outlet while $v$ did not last pay 6. Let $U,E$ count last payments from 6 to 7 and the outlet. The measured result follows from the switches below.

| Inlet | Placement | Entrances | U | E | $C_7$ | $C_3$ | $3U-2E$ |
|---|---|---:|---:|---:|---:|---:|---:|
| 7 | Both | 12,110 | 3,662 | 5,493 | 0 | 0 | 0 |
| 1 | Level 2 | 865 | 259 | 387 | −6 | 21 | 3 |
| 1 | Bounded 202 | 865 | 259 | 399 | 0 | −12 | −21 |

The last two rows use the [moved feeder](../../../experiments/tidal_shape/reply_area/three/TRANSFER.md) without extra opening funds at 7. In those four releases plus the 56 phase controls, all 60 miss $C_3=0$, $3U=2E$ and the conditional equalities at each centre. Only 22 pass $C_7=0$.

The payment ratios change too. With the feeder at 7, observer 0 issues 1,831 payments to 7 and as many to its outlet, and hears 4,647 from 7. Its net-to-direct ratio is $-2816/1831$. With the feeder at 1 the corresponding counts are 27, 27 and 9, giving $18/27$. The equality $3U=2E$ on the original release concerns last reports. Transferring the latter payment ratio to that release would fail.

## How to pair the readings

Let $T_i$ add one unit at $i$ and clear. Use rooted last doors, one resident each. A payment out of the twelve ends a trip, so the outlet operation is the identity. The [feeder proof](INLETS.md#why-the-trips-are-separate) establishes separation on the original four releases. Their books realize these same advances. Cyclic routing gives commuting advances and $T_i^3$ equal to the product of the three payee operations. Indeed the three extra payments can be made first and then cleared in any legal order. To see order independence, a first excess issue over another completed schedule would need more receipts than that schedule sent, although the payer lists are prefixes.

Write $T=T_7$. One complete cycle has length 12,110. The [verified stride](../../../experiments/tidal_shape/reply_area/three/TRANSFER.md) is $T_1=T^{6958}$. The three-payment identities give $T_6=T^3$ and $T_3=T^8$. Applying them at 1, X, Y and 8 gives the remaining exponents, modulo 12,110.

| Position | 7 | 6 | 3 | 1 | 0 | 2 | 8 | 9 | outlet |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Exponent $e_i$ | 1 | 3 | 8 | 6,958 | 8,764 | 7,216 | 3,367 | 10,093 | 0 |

At $i$ change just its last door to the next one paying $v$, provided this leaves no mutual pair. The new pattern is rooted because the graph is a tree. A grant at $i$ on the old pattern and a grant at $v$ on the new one give identical results. Their only difference is the first payment. So the new pattern occurs $e_i-e_v$ entrances later, cyclically. For the reverse switch take the negative displacement. This explains the three-entrance checks above.

Every payee of X, Y, 6, 7, 1 and 8 is in the table. Thus each available last door at any of these six is equally frequent **even given all eleven other last doors**. At 6 this pairs the two sides of each $C_v$. When 6 uses the outlet, all three doors at 7 are free and two point away, proving $U=2E/3$. The centres’ equalities together with these balances give the fourteen [contact readings](../../../experiments/tidal_shape/reply_area/three/closure/README.md), since the long cycle partitions into fourteen complete position-1 cycles by the stride. The reader also counts all fourteen directly. It checks all 102,576 permitted directed changes on each original circuit.

## A control using only X

On the drive entering at 1, count adjacent receipts from payers other than 1. Use X’s receipt and issue pairs 501 through 983 and the actual next receipt, number 984. The 483 comparisons require no entrance dates. In every one of the 60 moved and phase releases this count agrees with the cyclic count from the 865 registered trips.

| Count | 28 | 30 | 32 | 33 | 34 |
|---|---:|---:|---:|---:|---:|
| Releases | 20 | 8 | 8 | 10 | 14 |

The [two-bit test](LOCAL_RULE.md) would require $216/7$ on that book. The original drive at 7 powers a different branch, so the same bits there do not measure two passive returns. On 145 further [short feeder controls](../../../experiments/tidal_shape/reply_area/three/START.md), the 73 whose eleven books admit serial replay show 28 to 34 coincidences. The other 72 break strict alternation in the window. Agreement on this panel does not certify absence of overlap.

Run `python3 -IBS free.py`. The reader checks six archive hashes and matches the signed twelve-book suffixes from the registered cut. This uses the published entrance registration. No new native runs, elapsed-time calibration or inference of proper area are involved.
