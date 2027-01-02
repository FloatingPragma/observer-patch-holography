# How much of the last payment does a clock need?

**2b · OPH-09, OW-26 and OW-27.** With a common increasing conversion, a fixed additive price for the current entry and its predecessor works through **pair 289** on two preparations and fails at 290 for every choice of nonnegative prices. On B the [refitted table](SINGLE.md#how-the-fitted-clocks-fare) with one preceding entry covers pair 302 and both single grants. Reading two predecessors lets one table account for all three books through pair 302. The table fitted through 296 gives a wrong prediction before that point.

[Reader](curvature.py) · [Frozen tables and contradiction](memory.json) · [New payments](memory_tail.json.gz) · [Replacement table](replacement.json) · [Native check](curvature_native.py)

## Which clock?

Use [7 and 18 on the same continuing experiments](CURVATURE.md#what-the-observers-compare), dating receipts. At each issue or receipt add a constant price for the observed word ending at this entry. Start with shorter words at the beginning of the book. Keep the history across admissions. Add the relative origin at 18. A common increasing conversion preserves every strict comparison.

A word starts with the reader's number and a dot. Symbols 0, 1, 2 mean issues to the three neighbours in gateway order, 3, 4, 5 mean receipts in local priority order. At 7 the lists are both $(0,16,18)$. At 18 the lists are $(7,35,9)$ and $(7,9,35)$. Thus 18.14 charges a receipt from 9 immediately after an issue to 35. Prices use the reader's own journal alone. Unlisted words cost 11.

## One preceding entry

Write A for each of the openings $(3,3,0,0,0)$ and $(4,0,1,0,1)$, B for $(4,1,1,0,0)$. The table named **two** uses words of length at most two. On both A experiments, every required gap is at least 8 through pair 289. At pair 290 the payment path gives $X_{828}\to Y_{894}$, while the table predicts a gap of $-1450$.

For a proof covering all tables take the 21 rows named **terms**. Each gives a positive integer multiplier, a sign $s$ and two receipt numbers $i,j$. The required gap before conversion is $s(y_j-x_i)$, with origins included. All 21 arrows occur by pair 290 on each A experiment. Add their gaps with the indicated multipliers. Counting the words in the corresponding prefixes cancels both origins and all prices except four. The result is
$$
-2771650(p_{7.03}+p_{7.30})-649707(p_{18.14}+p_{18.51}).
$$
This cannot be a sum of strictly positive gaps. The B experiment differs. Its table **other** has a minimum gap of 5 through pair 296.

## Two preceding entries

The table **all** uses words of length at most three. It gives positive gaps on every opening through pair 296 with minimum 4. We obtained the positive controls by minimizing the largest price with every price and gap at least 1, scaling and rounding, then checking the integers. The proof and replay need only the supplied integer witnesses. Many tables can fit the same comparisons.

Before continuing natively we fixed the tables and predicted the following first failures from the earlier openings. Both service orders confirmed the paths in all 36 further releases, six pairs per opening.

| Opening | Table | First failing pair | Recorded order | Predicted gap |
|---|---|---|---|---:|
| Both A | all | 302 | $X_{861}\to Y_{933}$ | −106 |
| B | all | 298 | $X_{850}\to Y_{920}$ | −73 |
| B | other | 298 | $X_{850}\to Y_{920}$ | −602 |

The [replacement](replacement.json) was fitted **after** seeing the six further pairs. It uses two preceding entries and one origin difference across all openings. All 1,789 required comparisons per preparation pass with gap at least 10. For instance, on B it orders $X_{850}$ before $Y_{920}$ where the frozen table reverses them. There is no independent duration measurement here.

Thus two preceding entries are necessary and sufficient within this family for the three experiments together through pair 302. A price ignoring the predecessor is the special case of a price that remembers one. The [separate interval test](CURVATURE.md) covers fixed prices for the current entry alone. The separate conversions below change the result for one preceding entry. A clock selected independently of the comparisons would have to predict a fresh reading on the same books.

## One preceding entry with separate conversions

An independent [pair of price tables](separate.json) fits through 296 with one previous symbol by allowing a different conversion at each reader. A single table covers both A openings. The B opening has its own table. Both use $H=55\,000\,000$, $D=3\,996\,000\,000$ and
$$
X(x)=\frac1{1+\exp((D-x)/H)},\qquad Y(y)=\exp((y-D)/H).
$$
The rates are $X(1-X)/H$ and $Y/H$. The clock with a bounded range and the clock on a half-line each use the same formula across preparations. This control changes the memory premise of the [four groups](CURVATURE.md) and the common conversion premise of the 21 comparisons.

For each of the 1,755 comparisons per preparation through 296 the signed value of
$$
Y/X-1=\exp((y-x)/H)+\exp((y-D)/H)-1
$$
exceeds $1/20000$. The replay bounds $\exp(1/H)$ between $1+1/H$ and $H/(H-1)$, inverts for negative powers and rounds every multiplication outwards. Using just the indices instead gives five misses on each A and none on B.

In a separate check on the six further pairs already recorded, the tables pass through 297. At 298 both A openings require $Y_{922}\to X_{852}$ and B requires $X_{850}\to Y_{920}$. The two tables reverse those orders. This excludes those fits. A [replacement with separate intervals](SEPARATE.md) fits the 302 pairs. [A change of donor](SINGLE.md) then rejects both replacements and gives a strict bound at 7.
