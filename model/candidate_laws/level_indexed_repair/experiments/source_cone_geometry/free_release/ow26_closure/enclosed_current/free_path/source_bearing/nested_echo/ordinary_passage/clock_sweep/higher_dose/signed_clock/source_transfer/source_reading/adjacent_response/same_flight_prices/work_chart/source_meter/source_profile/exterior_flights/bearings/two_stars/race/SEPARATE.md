# Which interval at 18 lasts longer?

**2b · Bounded Level 202, seed 1477 · OPH-09, OW-26 and OW-27.** Observer 18 compares the gap from receipt 24 to 25 with the next gap. Two fitted clocks give opposite answers. Both preserve **all 5,367 required orders** on the same three experiments through pair 302. An independent local duration comparison could distinguish the clocks.

[Replay and prices](separate.py) · [Signed order](CURVATURE.md) · [Earlier fits](MEMORY.md) · [Common conversion control](replacement.json)

The prices below differ between openings. [One transferable table](TRANSFER_ORDER.md) also works through 302 with more freedom in the relative conversion. Its frozen check on two other grants has one tie where a strict order is required.

## What the clock reads

Keep the full opening and alternate single admissions at 7 and 20, clearing each. One pair counts two admissions. Only directed paths of matched payments and local order establish comparisons. A covers openings $(3,3,0,0,0)$ and $(4,0,1,0,1)$. B covers $(4,1,1,0,0)$.

At each issue or receipt add a positive price for its [symbol and the preceding symbol](MEMORY.md#which-clock), using just one symbol at the start. Date receipts only. With sums $x$ at 7 and $y$ at 18 including origins, use
$$
X(x)=\frac{1}{1+\exp((D-x)/H)},\qquad Y(y)=\exp((y-D)/H).
$$
Their rates are $X(1-X)/H$ and $Y/H$. Remembering the predecessor breaks the [equal increments premise](CURVATURE.md#four-groups-of-comparisons). The two conversions also break the [common conversion premise](MEMORY.md#one-preceding-entry).

The [earlier prices](separate.json) with $H=55\,000\,000$ and $D=3\,996\,000\,000$ pass through 297. At 298 they reverse $Y_{922}\to X_{852}$ on A and $X_{850}\to Y_{920}$ on B. The six additional pairs were already recorded when we tested these prices.

| Through 302, per opening | Earlier misses | Replacement misses | Replacement without conversions |
|---|---:|---:|---:|
| A | 9 | 0 | 13 |
| B | 4 | 0 | 6 |

**Replacement.** Use $H=80\,000\,000$ and $D=4\,166\,000\,000$. We fitted the prices retrospectively by linearizing $Y^{-1}(X(x))=x-H\log(1+\exp((x-D)/H))$ around the earlier sums, maximizing the minimum signed gap in that approximation, then checking the rounded prices against the actual conversions. One table serves both A experiments. B has its own prices and origin. The preparation selects the table. No rule selecting it from the reader's own prefix is inferred.

## Two different comparisons

**One observer's duration.** Read 18's entries 45 through 51 as $35\mid013\mid24$. The bars follow receipts 24 and 25 at entries 46 and 49. Entry 51 is receipt 26. The [second fit](replacement.json) uses the current and two preceding symbols with one common conversion and one table across all openings.

| Candidate local increments at 18 | 24 to 25 | 25 to 26 | Longer |
|---|---:|---:|---|
| Separate conversions, A | 17,257,876 | 20,000 | First |
| Separate conversions, B | 7,473,500 | 2,735,425 | First |
| Common conversion, all | 295 | 465 | Second |

Compare within each row. These are differences in the proposed **local indices**, before optical conversion. A measurement of which interval lasts longer would separate the proposed local clocks if those indices represent duration up to a positive change of units. The signed books give no such timing verdict. Arbitrary increasing regraduations preserve order alone.

**Two receipts with no agreed order.** At pair 82 the latest receipt of 18 reaching $X_{280}$ is $Y_{262}$. The latest receipt of 7 reaching $Y_{264}$ is $X_{278}$. Thus neither $X_{280}$ nor $Y_{264}$ reaches the other. Separate conversions place $Y_{264}$ first, with $1-Y_{264}/X_{280}>7/1000$. The common conversion places $X_{280}$ first, with index gap 39 on A and 42 on B. This difference in assigned dates alone has no operational verdict. It supplies no new causal edge.

## Exact checks

Run `python3 -IBS separate.py` here. [The archive reader](curvature.py) checks the routes, reconstructs the order and supplies 1,789 comparisons per opening. The replay uses integer bounds to check both replacements and every reversal of the earlier fit. For $s=+1$ when $X_i$ must precede $Y_j$, and $s=-1$ otherwise, the separate replacement satisfies
$$
s\left(\frac{Y_j}{X_i}-1\right)
=s\left(\exp((y_j-x_i)/H)+\exp((y_j-D)/H)-1\right)>\frac{1}{10000}.
$$
Bound $\exp(1/H)$ between $1+1/H$ and $H/(H-1)$, swap the bounds on inversion, then exponentiate by squaring with outward rounding at scale $10^{24}$. The common replacement has signed index gap at least 10. These margins verify order on this archive. Physical duration, propagation time and a gravitational response remain open.
