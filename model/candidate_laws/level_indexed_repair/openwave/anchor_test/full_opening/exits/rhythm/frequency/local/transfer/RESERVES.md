# What do the reserves spend per turn?

**2a and 2b · OW-02, OW-03 and OW-30.** With no purchase at 11, observer 18 can report **zero, one or two pulses** in twelve of its own issues. In every case the two reserves spend six units each, collection receives twelve, and every directed payment count is identical. This checks [the prompt payment](DURING.md) against the other 37 books. Earlier use of a unit is measurable even at fixed net expenditure.

[Signed books](prompt.json.gz) · [Replay](reserves.py) · [Live comparison of 11, 14 and 13](https://ldc.floatingpragma.ai/?view=openwave&experiment=prompt-payment)

## Which endpoints are compared?

On the same complete Level 0 opening 1744 take issue $s$ of 18. Include it, earlier local entries and all their predecessors under local order and matching each receipt to its issue. Repeat at issue $s+12$. Each worker counts the entries added on **its own book** between those two sets. There is no simultaneous slice. A directed payment can have its issue included and receipt outside. Count the change in these unmatched issues as $U$. They measure a boundary of the comparison and imply no physical travel time.

Let $D_0,D_1$ count issues minus receipts at the reserves. Let $G$ count extra grants admitted during the interval, $C$ the payments to collection and $H$ the change in unspent units outside the reserves, including those grants. Then

$$D_0+D_1+G=C+H+U.$$

Every internal issue cancels its receipt except for the change in unmatched issues. Both loads and the two grants at 32 precede the intervals. The comparison includes no claims about the cost of preparing the original sources.

## Outcomes and controls

On each of the 24 unperturbed prefixes take every integer start from 218 through 318. In all **2,424 overlapping intervals**, the counts on all 114 outgoing doors agree, adding to 420 issues. Each internal contact has as many receipts as issues in the interval. Each of the 36 other workers ends with the same balance it started with. Thus $G=H=U=0$ and $D_0=D_1=6$, $C=12$. The records include all three load splits, both priorities and all four preparations. Any fixed sum of costs assigned to individual doors gives the same answer on those intervals. A frequency inferred by counting pulses divides the same expenditure differently.

**Halve the interval.** Take six issues after 240 or 276. All 48 observations give the following totals. Omitting unmatched issues would misread the change in spendable balances.

| Preparation | $D_0$ | $D_1$ | $C$ | $H$ | $U$ |
|---|---:|---:|---:|---:|---:|
| Blank | 3 | 5 | 7 | 3 | −2 |
| A | 4 | 4 | 6 | 4 | −2 |
| B | 3 | 3 | 7 | 6 | −7 |
| Both | 4 | 4 | 6 | 11 | −9 |

**Make a purchase.** In each of the other 192 prefixes, one grant enters at 11, even when two attempts were scheduled. Count 48 issues starting at 240 for the first set of purchase positions or 276 for the shifted set. Collection always receives 48. Without a bid, four full intervals use 24 from each reserve. With the bid, one reserve can spend a unit less.

| Preparation | $D_0$ | $D_1$ | $H$ | $U$ |
|---|---:|---:|---:|---:|
| Blank | 23 | 24 | −1 | 1 |
| A | 24 | 23 | 0 | 0 |
| B | 23 | 24 | 1 | −1 |
| Both | 24 | 24 | 4 | −3 |

These are retrospective readings. They distinguish payment order from the total spent over a whole turn. They leave open a change in preparation work, an order-sensitive energy measurement or a response with a different detector. Run `python3 -IBS prompt.py` to reconstruct the histories and `python3 -IBS reserves.py` to check the endpoints and all totals.
