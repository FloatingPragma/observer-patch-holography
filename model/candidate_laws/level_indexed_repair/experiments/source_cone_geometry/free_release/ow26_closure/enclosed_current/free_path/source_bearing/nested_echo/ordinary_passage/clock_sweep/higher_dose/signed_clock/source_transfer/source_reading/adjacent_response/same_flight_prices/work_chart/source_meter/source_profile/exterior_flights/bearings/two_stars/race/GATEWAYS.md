# One relayed payment reverses the clock test

**2b · OPH-09, OW-26 and OW-27 · Level 202, seed 1477.** On each of the twelve [five-payment trials](THIRD.md), the same two clocks date the issues and receipts of **all 91 direct payments** between 7 and 18 in the right order. Every such fit predicts that a particular receipt at 18 comes **before** the issue at 7 that helped pay for it. Five local transfers establish the opposite order.

[Reader](gateways.py) · [Signed journals](books.json.gz) · [Follow-ups](third.json.gz) · [First funded path](../repeated/books.json.gz)

## The calibration at issue

Give each observer six constant nonnegative increments, three for receipts $a$ and three for issues $b$ on gateways 0, 1 and 7 in that order. Use $X$ for 7 and $Y$ for 18. At every journal event sum the increments through that event plus a local origin. Require each payment to arrive strictly after issue. A **common** increasing conversion of these sums to optical dates leaves all comparisons unchanged. The increments include any constant conversion of units. No price is attached to admitting a grant.

This tests the common-rate branch of the [interval clock proposition](THIRD.md#why-four-changes-are-decisive). When the optical rates agree as functions of optical date, integrating the reciprocal gives one index up to additive offsets. Three shared rate equalities suffice for quadratic rates. The comparison here assumes the common conversion. The earlier exclusion with separate quadratic rates used equal weights within a kind of entry. [Longer histories](CURVATURE.md) also exclude separate quadratic rates with fixed gateway prices even when only receipts are dated.

## What the direct payments require

For one matched ticket let its gap be the sum at receipt minus the sum at issue. Label it by the two credit readings in the order $(X,Y)$ and write $+$ for a payment to 18 and $-$ for one to 7. An issue leaves the credit reading unchanged. Match by the full contact key, including sender and directed ordinal.

| Fit | $Y$ origin minus $X$ origin | $a_X$ | $b_X$ | $a_Y$ | $b_Y$ | Minimum gap |
|---|---:|---|---|---|---|---:|
| Strict | 21 | 1,2,68 | 20,1,1 | 47,24,19 | 1,1,1 | 1 |
| Limit | 162 | 12,12,469 | 128,12,12 | 330,148,125 | 12,12,12 | 0 |

There is a sharp price for this fit. Add the gaps below with the indicated multipliers. Count the entries separately in each book. The sum is
$$
12a_{X,7}-408a_{X,0}-25a_{X,1}-12\sum_j b_{Y,j}.
$$

| Ticket | $-(19,8)$ | $-(88,47)$ | $+(93,53)$ | $+(103,62)$ | $-(142,106)$ |
|---|---:|---:|---:|---:|---:|
| Multiplier | 10 | 105 | 59 | 92 | 36 |

For positive increments the ratio of largest to smallest must exceed $469/12$. Adding an arbitrarily small positive multiple of the strict table to the limit table attains ratios arbitrarily close. This tests direct tickets alone. With just receipt increments, even that test fails. The gaps at $+(58,30),-(74,39),+(100,59),+(103,62),-(113,73)$ with multipliers $1,2,1,1,1$ sum to zero.

## One further comparison

Take the first funded release of the twenty pairs. These are issue and receipt **versions**, with both kinds of entry counted at their own home. The reader matches each payment by its position on its directed link in the released books. It adds each home’s preceding issue and receipt counts to locate the two versions.

| Link | Issue | Receipt |
|---|---:|---:|
| 7 to 16 | 195 | 165 |
| 16 to 33 | 168 | 101 |
| 33 to 52 | 102 | 69 |
| 52 to 35 | 70 | 73 |
| 35 to 18 | 76 | 112 |

Each intermediate receipt precedes the next issue on the same book. Thus $D=Y[112]-X[195]$ in index units must be positive. The displayed strict fit gives $-21$. For **any** table add twice $D$ to the four direct gaps
$$
 +(33,15),\quad -(47,24),\quad -(74,39),\quad -(105,64).
$$
The result is $-a_{X,0}-2b_{X,1}$ by counting. All other increments and the offset cancel. This is impossible with nonnegative increments, even when each opening gets a different table.

[Dating only receipts](TARIFFS.md) allows a fit on these short experiments when the issues still affect the next reading. [The longer experiment](TRANSFER_CLOCK.md) checks how long that weaker convention survives.

Run `python3 -IBS gateways.py`. All bounds use exact sums of integers.
