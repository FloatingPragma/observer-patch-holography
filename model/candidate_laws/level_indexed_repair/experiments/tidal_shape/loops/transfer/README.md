# Which clock predictions survive a second change of funding?

**2a and 2b · OPH-09 and OW-27.** Observer 25 hears two reports. In between, 3 must receive two reports of its own. Our earlier clock table assigns 48 units to the outside interval and 264 to the inside one. **That table fails.** No choice of when either clock starts, or how long the payments wait, can reverse the order of the four receipts.

## Test fixed before the new runs

Use the [plan](PLAN.md) and the [bounded Level 202 releases](../SOURCE.md), seed 1477, q97, after 18’s receipt 57. Each of twelve buyers starts with a grant of seven. Move zero, one or two from 46 to 14. Compare A, B and C with ordinary and reversed receipt priority at 27. Two service traversals agree. C repeats A’s signed records after the cut and its priced bit, so the 18 runs give 12 distinct sets of books. The additional purchase is a preparation, with no change to the law.

The [original 575 prices](../ADVANCE.md) assign a duration to a receipt gap using the reader and its last nine entries, distinguishing payment from receipt. At 27 one history also uses whether the latest delivered count from 12 advanced. The prices came from A and B with zero or one unit moved. Observers 3, 5, 7, 25 and 27 may each choose a fresh origin on each release. A common conversion of their prices is an assumption.

* **Payment order alone.** On B with two moved, both priorities give $25[184]\prec3[162]\prec3[163]\prec25[185]$. The numbers are each reader’s own receipt counts. All four new distinct books have at least one such conflict using only previously priced histories.
* **Repeated launches.** With [repeating launch gaps plus travel contrasts](../PRICES.md), the intervals between two arrivals must agree at the two recipients. Of 172 comparisons, 138 repeat previous equations and pass, 32 need unknown prices and two give the same new equation. On B the table assigns 216 to 5’s interval from 222 to 229 and 168 to 25’s from 156 to 161. This failure depends on the extra timing premise. The containment failure above stands independently.

## What the registered counts mean

On A with one moved, ordinary priority, 5 sends to 12 and hears a reply in each window. A receipt at another observer lies strictly inside if it learns the opening mark and its own mark can return by the end. Follow actual payment paths in both directions.

| Window at 5 | Receipts inside at 12 | Inside at 27 | Latest count from 46 at 5 | Inside at 46 |
|---|---|---|---|---|
| 243 to 244 | 243–244 | 193–195 | 171 to 175 | None |
| 252 to 253 | 251–253 | 202–203 | 182 to 184 | 184 |

The count from 46 advances by four in the first window. Yet 46 first learns the starting mark at 176, too late to put **any** of those four receipts strictly inside. Two passive registrations at 5, with 12 and 46 in separate copies, verify the path calculation on 7,610 delivered marks after accounting for the cut and 7,538 adjacent windows. For 27 use the payment chains through 12.

Across all 24 ordered pairs of echoes matching the two histories at 5, only this pair has both more receipts at 12 and fewer at 27 in the later window. Three more have just the first sign, two just the second, and 18 neither. All 24 are on the earlier one-unit releases. The additional two-unit releases have no eligible pair and give no independent repeat of this test.

## The complete prediction for four intervals

Use ordinary priority. Write $[i,j]$ for the interval from receipt $i$ to receipt $j$ of the named observer.

| Duration | Reader | Purchase | Interval |
|---|---:|---|---|
| $X$ | 27 | B, unchanged | [205,206] |
| $N$ | 5 | A, one moved | [252,253] |
| $D$ | 5 | A, one moved | [243,244] |
| $Y$ | 27 | A, one moved | [207,209] |

**The exact joint range in the nine-entry class is**

$$
X>N>\max(D,Y),\qquad D>0,\quad Y>0.
$$

Thus a calibrated measurement of $N$ sets a floor for $X$ and a ceiling for $Y$. Reading $D$ and $Y$ alone cannot tell which is longer. In particular, every pair of ratios $N/D>1$ and $X/Y>1$ is possible together. Choose $N$ strictly between $Y$ and $X$ and set $D$ from the desired ratio.

**Why the bounds hold.** The [two delivery chains](../HISTORY.md) enclose 5’s [254,255] in $X$ on B, and $Y$ in 5’s [258,259] on moved A. At 5 both enclosing tests use precisely the history ending at 253 on moved A. Equal prices for just these three gaps give $X>N>Y$. Separately, the [cancellation at 25 and 5](../ADVANCE.md) gives $N>D$. Both steps use strict order alone once the specified local durations repeat. No travel times enter.

**Why the bounds are sharp.** Even requiring all 528 launch comparisons, a new joint fit on 709 histories obeys all 117,404 events in the twelve distinct books. The [integer tables](joint.json.gz) give one strict solution and five changes of prices and local origins that separately preserve all equations, weak order and nonnegative prices. In the order $(X,N,D,Y)$ these changes are positive multiples of

$$
(1,0,0,0),\quad (1,1,i,j)\quad\text{with } i,j\in\{0,1\}.
$$

For any proposed durations inside the bounds, subtract a sufficiently small positive multiple of the strict solution so the remainder still satisfies them. For the remainder, use $X-N$ copies of the first direction after normalization. Distribute weight $N$ over the other four with independent shares $D/N$ and $Y/N$ on the two ones. Adding back the strict solution gives the requested durations with every price positive and every payment strictly ordered. The weak tables alone would allow simultaneous events. They serve only as directions. The fit is retrospective.

**What would decide more.** Compare 5’s gaps ending at 253 and 259 on A and 255 on B against an independent local rhythm. Their equality is the transfer premise. An error bound on each comparison with $N$ enlarges the corresponding bound on $X$ or $Y$ by that absolute error. The data establish payment order and returned counts. An interpretation as proper duration or gravitational redshift still needs an independent physical calibration.

## Replay

Run **python3 -IBS read.py** and **python3 -IBS marks.py** here. The [first check](read.py) reconstructs the [new purchases](books.json.gz), matches the launches, verifies the chains and inserts every unpriced event in order. Each table lists prices in sorted history order and five local origins per distinct release, ordered by amount moved, priority, then A or B. The [second check](marks.py) compares the [registrations](marks.json.gz) with full sets of earlier receipts. With the simulation dependencies, run [acquire.py](acquire.py) and [marks_native.py](marks_native.py) without arguments to repeat the settlements and compare the archives.
