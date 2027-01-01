# One list of short circuits for 207 observers

**2a and 2b · [Bounded Level 202, q97](../../CLOCK.md), seed 1477.** Take moved A and B after 18's credit 57 at both receiving priorities of 27. Keep each purchase separate. A single list of circuit prices suffices for both trials. B can stop three readings earlier.

| What must be predicted | A | B |
|---|---:|---:|
| Intake closes | 3,823 | 3,793 |
| Consecutive intervals on individual books | 3,616 | 3,586 |
| Prices from the [common list](panel.json) | 102 | 99 |
| Independent ratios after choosing one scale | 101 | 98 |
| Intervals still free with **all** two-way prices | 178 | 147 |
| Additional independent directions needed in that case | 26 | 24 |

Use [the same elapsed-time hypothesis](../EDGE.md) within a trial. Each selected payment runs between two named intake closes. Each ordered pair of observers has one positive delay on these payments, measured in comparable units. All registered event orders are strict. A circuit price adds these directed delays around a closed walk. It includes the handling in this comparison. The books alone give no independent measurement of the prices.

Take the first 99 circuits in `panel.json` on both trials. They comprise 71 two-way links and 28 oriented hexagons. Each list of vertices returns to its start. A uses three more circuits, the pair 227–276 and the two paths
$$
 112\to141\to180\to227\to190\to149\to112,\qquad
 143\to174\to219\to268\to229\to182\to143.
$$
Divide by the first price, the round trip between 1 and 2, separately for each trial. Reuse the list of questions. Allow different numerical answers. This minimizes the number of scalar prices needed to recover all local intervals up to one scale for each of the two books. It does not minimize the cost of any apparatus or count of grants.

## A smaller test for observer 233

Write $D(i,j)$ for a two-way price and $R=D(0,5)$. Let $[i,j]_v$ denote elapsed time from receipt close $i$ to $j$ at $v$ in the compared units. Use local counts from the cut for newly occupied readers and lifetime receipt numbers at the others. On both A and B the payment equations give
$$
 [3,5]_{233}=10R,\qquad
 [3,4]_{233}=8R-D(149,186)-D(186,233).
$$
The two individual round trips and the reference thus recover the fraction. Only the **sum** needs to transfer if a later apparatus already supplies it. At fixed $R$, none of the 246 two-way prices or 130 simple directed hexagon prices alone determines this interval over all compatible datings. This last count concerns a single primitive circuit. It permits a specially combined reading such as the sum.

For example, in units of $R$ the sum must be $2,6/7,24/13$ for the respective [three hypotheses](../seven/THREE.md) $3/5,5/7,8/13$. A later measured sum of 2 could exclude the last two if the combined error, including transfer, were strictly below $2/13$. For phase comparisons with unbounded winding even smaller errors in this fraction can matter. There is no claim that the sum stays fixed when the load changes.

## A failure with every two-way price known

Assign every directed delay 10,000 units. Alternatively add or subtract the sparse `shift` in the table for that purchase. The reader checks strict dating of the **entire** earlier book under both signs and both priorities. Each two-way price stays 20,000.

* On A, $[3,4]_{313}$ is $300000\mp1$. The circuit $(172,211,258,313,266,217)$ costs $60000\pm1$.
* On B, $[27,28]_{20}$ is $80000\mp1$. The circuit $(9,18,35,56,37,20)$ costs $60000\mp1$.

These are possible durations under the stated timing class. No choice of origin or common unit removes the difference relative to $R$.

For a direct forecast on A, write $H$ for the first indicated hexagon on A. The exact linear prediction from the list is
$$
 [3,4]_{313}=9D(162,203)+9D(59,84)-D(217,262)+D(266,313)-H.
$$
The [reader](check.py) prints coefficients for both control intervals and for 233. Its `predict` function also accepts any adjacent pair in the book.

## Why the list is minimal

The selected payment graph on intake closes is connected as an undirected graph, with 4,846 edges on A and 4,801 on B. Write each date as a common origin plus the signed sum of directed prices on a spanning-tree path. Each remaining edge imposes one linear relation. Work on the 520 observed directions with the same 207 observer names in each purchase. The path relations have rank 212 on A and 215 on B. They are all the equality constraints, since the path construction itself gives the dates once the relations hold. Every required strict inequality holds at the uniform assignment with room to perturb it. This includes the order of the events away from these closes by the explicit extension in the replay.

Adding a difference $h(v)-h(u)$ to each directed price $u\to v$ shifts dates at each observer by a constant. The 206 independent shifts vanish on every circuit. Conversely equal circuit sums, with signs allowed for traversing an edge backwards, force such a difference by path integration. Thus all cycle forms lie in a space of dimension $520-206=314$. Every local gap is such a form since its path starts and ends at the same observer. So are all the payment relations.

Exact elimination reaches 314 by appending the local gaps to the relations and independently reaches 314 by appending the listed circuits. The table's `local` triples give an alternative basis in the form (observer, first receipt, second receipt) with the same scale requirement. To predict a gap, eliminate its path form against the relations and the price list, keeping a formal variable per price. The remaining equation gives the coefficients. The replay substitutes them back. All 7,202 interval forms reduce to zero modulo these bases.

With fewer independent scalar linear prices, at least one gap remains outside their span with the relations. Its value changes on a null direction of the supplied equations. Both sufficiently small signs of that change respect positivity and the strict inequalities. Fixing one nonzero reference removes exactly one dimension. The same rank test with all two-way prices reaches only 288 on A and 290 on B. The 178 and 147 are counts of individual intervals outside that span, including dependent ones.

To compare a later calibration with an earlier book, test first whether its prices satisfy the earlier relations and admit strict dates. When both calibrations are admissible for the same earlier trial, equality of the listed ratios after matching the scale is equivalent to agreement of every earlier local interval up to that scale. Observer-specific origins can differ. If the same uniform price assignment is admissible on every continuation and each continuation forces the answer, comparing those forced answers supplies no independent elapsed-time evidence. A measured circuit or interval carrying its own timing information could challenge it.

Run `python3 -IBS check.py` here. It reuses the signed archive and the strict-order and clock checks of [the five-stop test](../LAUNCH.md), verifies the ranks, generates both lists and the controls and compares them with [the recorded table](panel.json). The two exchanges used to choose the common list came from searching over independent subsets. The replay checks the resulting bases directly.
