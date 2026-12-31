# Can the receipts supply the missing volume measurement?

At Level 4, receiver 52 and its correspondents count **3,159 receipts** inside one interval. A three-dimensional volume reconstruction with the [panel dates](RING.md) and a common conversion would require **at least 4,780**. No choice of a spatially uniform expansion rate repairs the difference in flat or simply connected hyperbolic space. This tests a proposed reading of level-indexed repair v0.1. The final law remains open.

## 1 · Settlement and 2a · The census

Use the [same preparations, addresses and books](OPTICAL.md#1--settlement-and-2a--seven-receivers). The comparison is retrospective. The tips are the closes of groups of three receipts at one of the six corner receivers. Match issue to receipt and follow local order. Count every receipt strictly between the tips in that order, including records from outside the 61 receivers. A participant contributes its entries after the earlier tip that can reach the later tip. No date from the simulator enters the census.

| Marks at 52 | Receipts by the three local intake slots | Issues by the three local exit slots |
| --- | ---: | ---: |
| 1 to 13 | 990, 1,066, 1,103 | 1,053, 1,045, 1,038 |
| 1 to 7 | 142, 163, 173 | 156, 156, 159 |
| 4 to 10 | 142, 163, 173 | 156, 156, 159 |
| 7 to 13 | 142, 163, 173 | 156, 156, 159 |

These are all the contributing stations' local slot counts pooled by slot. Run `python -IBS optical_counts.py` here. The [reader](optical_counts.py) traces the upper tip backwards and retains entries reached from the lower tip. A [second implementation](../../test_paired_fronts.py) propagates two cut positions per book in opposite directions and counts the receipts between them.

## 2b · An inequality that allows arbitrary expansion

The [count clock theorem](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex) requires a suitable population of events measuring volume. The [split test](../interval_clock/SPLIT.md) checks flat spacetime even with unknown motion. Here the receiver is comoving and the scale factor is arbitrary. Test whether a count can estimate the volume of each metric diamond even if some individual payments miss possible signals. The hypothesis of a common conversion from counts to volume is separate from the interpretation of individual paths.

Take the minimizing panel dates as conformal dates. At the six corners these dates are fixed up to origin and unit under the [static criterion](RING.md#why-all-minimizers-agree). This is an explicit choice of dating. Use the same dates for the comparison with curved spaces. Assume
\[
 ds^2=A(\eta)^2(-d\eta^2+d\sigma^2)
\]
with positive \(A\). Let \(B(r)\) be the spatial volume in \(d\sigma^2\) of a ball of radius \(r\). A light signal travels one unit of spatial distance per unit of conformal time. At each date the metric diamond between marks \(i,j\) therefore cuts out a ball of radius
\[
 h_{ij}(\eta)=\max(0,\min(\eta-i,j-\eta)).
\]
Its four-volume is \(V_{ij}=\int A(\eta)^4 B(h_{ij}(\eta))\,d\eta\).

The three overlapping comparisons have a useful exact relation
\[
 h_{1,13}=h_{1,7}+2h_{4,10}+h_{7,13}.
\]
Check the five knots 1, 4, 7, 10 and 13. Each side is linear between them and vanishes outside. In Euclidean space \(B(r)=4\pi r^3/3\). Cubing the identity, keeping only the pure cubes and integrating gives
\[
 \boxed{V_{1,13}\ge V_{1,7}+8V_{4,10}+V_{7,13}}.
\]
It suffices that \(B(r)/r^3\) be nondecreasing, since one can bound each smaller ball with the ratio at the largest radius. In hyperbolic space of curvature radius \(R\), the ball volume is \(4\pi\int_0^r R^2\sinh^2(u/R)\,du\). Substitute \(u=rs\) and use that \(\sinh z/z\) increases for positive \(z\). Neither argument requires a growth law for \(A\).

### The size of the discrepancy

With \(N\) the strict receipt count at 52, the required comparison is \(3159\ge10\cdot478\), which fails. Even adding both tips to the whole leaves the failure. If each true volume lies between \((1-\epsilon)K N\) and \((1+\epsilon)K N\) with one \(K>0\), then
\[
 \epsilon\ge\frac{4780-3159}{4780+3159}=\frac{1621}{7939}>20.4\%.
\]
The bound is deterministic.

The failure extends to every fixed nonnegative weighting of the six slot types, excluding all zero. The three short vectors coincide. The ratio of the whole to a short count is a weighted average of six component ratios. Even the largest at 52 is \(495/71<7\). Across all six corners in all four recordings the largest component ratio is \(1026/127<8.08\), below the required ten. This test permits a different weighting for each comparison of four intervals. It does not cover weights changing by address, tag, epoch or interaction.

### How large a change in the dates or geometry?

* **Unequal dates.** Allow arbitrary increasing conformal dates at 52. Put \(d\) equal to the shorter of the spans from 1 to 4 and from 10 to 13, and \(w\) equal to half the span from 4 to 10. Throughout the middle diamond the large radius exceeds the middle radius by at least \(d\), while the middle radius is at most \(w\). The same ball bound gives \(V_{1,13}\ge(1+d/w)^3 V_{4,10}\). With exact receipt conversion this requires \(d/w\le(3159/478)^{1/3}-1<0.877\). At least one outer span would have to shrink by more than 12.3% relative to the inner mean.
* **A round spatial sphere.** Keep the panel dates. A sphere of radius \(R\) has radial volume element \(4\pi R^2\sin^2(u/R)\,du\) out to \(\pi R\). For \(6\le\pi R\), use \(z^2-z^4/3\le\sin^2 z\le z^2\) and integrate. The lower bound follows from the fourth-order upper bound for \(\cos(2z)\). For \(r\le6\) the ratio of the ball volume to its Euclidean value lies between \(1-r^2/(5R^2)\) and one. Thus \(3159\ge (1-36/(5R^2))4780\) is necessary, giving \(R<4.61\) panel units. The same limit holds immediately if \(6>\pi R\). This gives no fit or curvature measurement.

The counts constrain one proposed bridge from an observer's book to volume. A different population, a different dating or a nonuniform spatial response needs its own calibration. The [two clock readings](OPTICAL.md#2b--why-one-elapsed-time-calibration-is-insufficient) remain examples of what the payment order alone permits.
