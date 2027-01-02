# How uneven would the issue clock have to be?

**2b · Same [openings and clocks](README.md).** Keep the one-unit release at 52. Adding one or two units moves issues across the replies from 33 and 79 while the responder words through those replies stay fixed.

## Which comparisons transfer?

Put 0 through 8, 12 or 24 extra units at receipt 35 of 52, or 1 through 8 or 12 just after U. These [60 settings](books.json.gz) have 52 registered separately with 33 and 79. The [45 split settings](split.json.gz) add registration with 35. Put $k=0,1,2,3,n$ at receipt 35 and the balance at 36 for $n=8,11,19$. [The verifier](read.py) checks both directions.

At 52 codes 0, 1, 2 mean issues to 79, 35, 33. Codes 3, 4, 5 mean receipts from 33, 35, 79. Without extra funds the word is 1423051. Let $X$ time U to receipt 36 via 33 and $Y$ time V to receipt 37 via 79, 110 and 79 again. Including the prefix, the directed ticket numbers are 12 and 17 for X, then 13, 7, 4 and 7 for Y. The four settings with one or two extra units still give 40 at 33, 3152 at 79 and 32 at 110 through their replies. The report at 79 changes. V brings credit 35 if funded at receipt 35 and 36 if funded just after U. Fixed arm durations are a separate hypothesis.

With three or more extra units a second payment to 79 arrives before 110's reply. Observer 79 reads 31352. The last of 52's three reports from 79 changes from 21 to 22. On the split settings five, three and four issues intervene between V and its return for $k=0,1,\ge2$ respectively. For one versus two early units W′ crosses receipt 37. Observer 35 at credit 40 hears 36 versus 35 from 52. From two early units on, the full books and reports at fixed total match through settlement. Some gaps wait for funding. The [full-stock test](README.md#can-five-issues-serve-as-a-clock) removes that objection.

## Three accounts of the earlier observations

On the [older panel](../TURNS.md), price every flight at one and use nonnegative handling charges. [Three tables](prices.py) give the same required interval ratios at 16 and 83 on A and C. Each preserves the 298 checks of repeated intervals in 59 groups. At 52 let $L,J$ time receipts 35 to 36 and 36 to 37 on the unassisted release.

| Handling table | $L$ | $J$ | $X$ | $Y$ | Infimum of pooled spread below |
|---|---:|---:|---:|---:|---:|
| Published memory rule | 48 | 32 | 3 | 31 | 31/3 |
| Short wait | 2 | 38 | 2 | 4 | 2 |
| Long wait | 2 | 38 | 2 | 16 | 8 |

Between the last two tables the wait on $52\to79\to110$ increases from 0 to 12. Two waits drop by 12 on $33\to54\to33$ and on the marked turn $33\to52\to79$ specified in the code. The original ratio alone cannot determine the arm prices.

When funded at receipt 35, V precedes receipt 36, so $J<Y$ and $L\ge X$. Both 2 to 38 tables fail if asked to transfer $L/J$ along with their arm prices. For the first table put V one or two units after U. Then $J=31+(V-U)-3$ using the letters for issue dates. Changing the initial wait at 52 can give $L=3J/2$ for this comparison. Transfer of the whole handling table remains open.

## Sharp bound on four projected schedules

Pool consecutive issue gaps starting at U through the first issue after receipt 37 on the four settings with one or two extra units. Suppose the gaps lie between $m>0$ and $M$, arm durations repeat and issue versus receipt order is strict. With two early units, W precedes receipt 36, so $2m<X$. With one early unit, receipt 37 precedes U′, so $Y<2M$. Hence $M/m>Y/X$.

For $Y\ge2X$ approach the bound with $m=X/2-\epsilon$, $M=Y/2+\epsilon$ for sufficiently small positive $\epsilon$. Start U at zero. Put $d=m$ when funded at receipt 35 and $d=M$ when funded just after U.

| Extra units | Gaps | Issues from U before receipt 36, early or late | Before 37 |
|---|---|---|---:|
| One | $d,M,M$ | 2 or 1 | 3 |
| Two | $d,m,M,M$ | 3 or 1 | 4 |

Returns at $X$ and $d+Y$ give exactly those positions. With only the early two-unit comparison, $Y$ is less than the sum of three gaps from V. The first plus the gap U to V is less than $X$, so $Y<X-m+2M$. With $2m<X$ this gives $M/m>Y/X-1/2$. Approach it with $m,m,M,M$ and $M=Y/2-X/4+\epsilon$. These sharp bounds concern the stated endpoint orders only.

Run `python3 -IBS read.py` and `python3 -IBS prices.py` here.
