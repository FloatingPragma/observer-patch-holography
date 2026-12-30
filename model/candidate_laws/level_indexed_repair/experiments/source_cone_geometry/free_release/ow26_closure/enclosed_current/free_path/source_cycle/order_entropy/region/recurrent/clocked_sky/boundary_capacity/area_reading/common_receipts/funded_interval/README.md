# Who paid for the flight?

On a four-home aperture of the Level 2 sphere, observer 0 can work out how many grants each home supplied, how many credits each neighbour earned on its own clock, and how many payments left through each numbered exit. It uses its own signed book during the exposure and a [restoring query](../README.md) on either side. Each query costs six grants at 0 and advances its clock three credits. The laboratory specifies when to open and close the exposure. At those boundaries ordinary service has cleared, all internal transfers have arrived, and each working home holds the same stock as at the opening.

### How the observer reads a source

Each leaf has one door to 0 and two to the collector. Consider a leaf whose last door was $s$ before the exposure and $t$ afterwards, as measured by the queries. Write $m=(t-s)\bmod 3$. In every three successive payments, this leaf returns exactly one unit to 0. Count $R$ such returns in 0’s book. Put $b=1$ if the leaf’s return door lies in the extra $m$ doors starting at $s+1$, and $b=0$ otherwise. Its issue count is uniquely

$$n=3(R-b)+m.$$

Observer 0 also knows how many units $C$ it sent to this leaf. Those $C$ receipts are exactly the leaf’s earned clock credits during the cleared exposure. With equal opening and closing stocks, its locally funded amount is $n-C$. The numbered exits each occur once per full turn and once more if their door occurs on the tail. At 0, the funded amount equals its sends less its receipts. This argument allows any finite number of completed purchases. An unmatched payment in flight or a stock change would require its own balance term. [Machine-checked cyclic count](CountIssues.lean) · [Local reader](read.py)

### What the books show

| Comparison | Reading at 0 |
| --- | --- |
| 19 prospectively registered windows | Every complete opening, interval and closing word matched the forecast. The recovered grants, exits and clock increments agreed with the private books. Six cases repeat the same archived opening purchase. |
| Sixteen purchases, four funded by each home | The four homes made 11, 8, 8 and 7 payments. Observer 0 recovered four grants at each. |
| 7 pays then 33 pays, repeated in reverse | 0 recovered one grant at each and the two numbered exits. The whole central word between queries was empty on both exposures. The two laboratory orderings are indistinguishable to 0. |

For a single grant, the source and numbered exit are unique. Only one extra unit can pay at any time, so the decoded opening doors and the inferred source fix the entire ordered payment path. This reproduced **all 3,888 routes, all four last-door readings at closure and all numbered exits** on the two continuous drives. The initial query for the first purchase of each drive was made on a separate copy at its identical warmed opening. The other 3,886 purchases have both queries on the continuing bank. Removing the queries gives the original science words.

Among those routes, 576 of 1,728 on the first drive and 720 of 2,160 on the second end at a numbered outlet of 33. Using only the recovered source, outlet and last doors gives the signed area tables at both outlets. For source 33, the squared area of the specified section is **1/84** in the statistical work ruler. The orientation-sensitive reading distinguishes it from 1/28, which fits the unsigned counts. Thus the regional [entropy and area comparison](../../survey_geometry/BALANCE.md) has an independently recoverable source and clock selection. Relating its statistical area to a physical radar area, or its grant to inertial mass, remains a separate measurement.

[Registered comparisons](PLAN.md) · [Complete books](grouped-books.json.gz) · [Acquisition](acquire.py)

Run `python3 -IBS forecast.py` and `python3 -IBS read.py`. In the reference-law environment, `python -IB acquire.py` regenerates the grouped exposures and compares them with the archive.
