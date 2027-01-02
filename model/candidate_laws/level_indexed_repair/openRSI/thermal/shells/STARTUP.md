# Can 10 learn its rate before using it?

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** Yes, in the [balanced comparison with 19](PRICE.md). The first four entries suffice, with one choice of phase across the entire family. A uniform entry price from the beginning fails if the same early local records must have the same elapsed readings in 19's units.

[Native records](warning.json.gz) · [Longer runs](BOTH.md) · [Replay](startup.py)

## A test with 40 units per payer

Use command one, zero shift and route and thresholds 113 and 118 after clearance. Compare A with 3 and 10 funded to B with 21 and 10 funded. Do this separately at each intake priority. Square brackets count **receipts** at 19 and 40 and **signed entries** at 10.

Through entry 3 at 10 the local openings, grants and doors agree. All three entries are issues, to 42, 3 and 23. No incoming record has arrived. Entry 4 is a receipt from 3 in A and a payment to 42 in B.

From receipt 2 to 11 at 19 the latest carried mark from 40 advances three times by three and six times by zero in each trial. Any common additive price by advance gives the same duration D. Put $p=0$ for ordinary priority and 1 for reversed. Directed payments and local order give

| Trial | Order |
|---|---|
| A | $19[2]\prec10[26+p]\prec10[105]\prec19[11]$ |
| B | $10[10]\prec19[2]\prec19[11]\prec10[83]$ |

With a uniform price per entry at 10 on each trial, in 19's units, $(79-p)s_A<D<73s_B$. Thus $s_B/s_A>(79-p)/73$ even with free offsets and waits. If a fixed local instrument gives the same early elapsed readings, the conversion to 19 would have to change. The test assumes the early issues can be resolved separately. The record order alone cannot establish that.

## A rule using only the signed prefix

Give 19's first receipt date zero in the comparison and charge 242 per unchanged raw mark and 385 per positive advance here. Use the [PRICE units](PRICE.md#can-the-example-respect-the-whole-order-at-every-balanced-size). At 10 charge one per entry **through** the identifying entry r. Use s only on later gaps.

| What 10 sees | Funded pair | r | s |
|---|---|---:|---:|
| Three issues, then receipt from 3 | 3, 10 | 4 | 869/29 |
| Three issues, then payment to 42 | 21, 10 | 4 | 1738/43 |
| First entry from 3 | 3, 38 | 1 | 158/3 |
| First entry from 23 | 21, 38 | 1 | 869/9 |

Translate entry i to $\min(i,r)+s\max(0,i-r)-95$. The subtraction is one common choice of relative phase. Both observers can assign the local increments without being told the placement.

The replay checks all comparable dates on the eight books for 20, 40, 60, 80, 1,820 and 3,120 units per donor. The [same recurrence](WARNING.md#why-40-more-units-on-each-side-add-12-receipts-at-each-end) covers every positive multiple of 20 in the integer rule. The identifying prefix precedes the repeated part. Inserting a block adds 3,476 to both prescribed date sequences. Propagate the largest dated predecessor along each book and payment. At the second insertion all eight propagated values shift by exactly 3,476, preserving the order check through any further insertion and the unchanged tail.

## What if 40 also prices its marks?

On the balanced 40-unit trials try the same raw-mark rule at 40, with a free positive gain g common across placements. Both intervals at 10 start after it has chosen its rate.

* At 21 and 38, $10[24]\prec40[9]\prec40[10]\prec10[27]$ in both priorities. The advance of three requires $385g<3(869/9)$, hence $g<1$.
* At 21 and 10, reversed priority gives $40[1]\prec10[7]\prec10[19]\prec40[3]$. Two zero advances require $484g>12(1738/43)$, hence $g>1$.

This excludes that extension even with independent origins. [FORTY](FORTY.md) tests transfer from the separate 104 preparation with uniform entries there. Here the contradiction uses only balanced trials and the listed later rates. The construction checks dates against order. A physical clock, an autonomous detector and a conversion of its excitation to gravitational mass remain open.

Run `python3 -IBS startup.py` here.
