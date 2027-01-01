# Can three flashes reach the six receivers in the recorded order?

**In a static flat description, direct light alone cannot give these first reports.** Even giving each receiver its own constant clock rate, some receiver needs a difference in reporting delay greater than \(7-4\sqrt3\), about 0.072 of its own step. One tenth of a step suffices for the grouped readings. Counting each individual receipt as a steady tick gives a stronger test.

This calculation uses the [existing settled books](MOVING.md) of level-indexed repair v0.1. The final law remains open. A static flat description here means stations at rest together in a Minkowski chart. Each flash can come from an arbitrary point at an arbitrary time. The result also holds for plane fronts and in any spatial dimension. It leaves motion, other propagation laws, clock changes and reporting delays as alternatives to curvature.

A [separate comparison of 61 clocks](RING.md) allows every local rate to vary and tests what follows when receivers also use missing paths.

## 2a · What the receivers compare

A close at local index \(n\) is the end of receipt \(3n\). Close zero is that book's opening. Number the three beacon labels in their launch roster order. Select the receivers whose first receipts carrying each label fall at the six permutations of groups 4, 8 and 12. For example, 1470 first hears label 1 on receipt 11 and label 2 on receipt 34 in the ordinary priority. At 1886 the order reverses.

| First and last label | Level 3 | Bounded Level 202 | Credit spans on Level 3 | Reversed priority | Bounded Level 202 spans |
|---|---|---|---|---|---|
| 1 then 2, and reverse | 1470, 1886 | 748, 2414 | 23, 24 | 24, 23 | 24, 24 |
| 1 then 3, and reverse | 1502, 2526 | 570, 2426 | 24, 23 | 23, 24 | 24, 23 |
| 2 then 3, and reverse | 1854, 2462 | 1326, 1604 | 23, 24 | 24, 23 | 23, 22 |

The central receiver O is 2302 on Level 3 and 1338 on the bounded patch. The [reader](triangle.py) follows paired payments by ordinal, checks payloads and finds four paths for each selected receiver P. For \(n=0,8\) it finds both
\[
 P_n\prec O_{n+4},\qquad O_n\prec P_{n+4}.
\]
All 24 paths exist in each of the three recordings. The Level 3 stock-two control has no such six receivers. Each calculation uses one recording. Neither synchronized openings nor the absence of a path is needed.

## 2b · From these paths to an angle constraint

Use light speed one. Let each local step last \(\tau_P>0\) at P and \(\tau_O>0\) at O. Allow a free clock origin at every station. Require the paths above to be causal. Let the differences between reporting delays at P be at most \(D\tau_P\). An arbitrary common delay there cancels.

**How far away can P be?** Write \(r_P\) for the distance from O. Add the inequalities for the path from \(P_0\) to \(O_4\) and from \(O_8\) to \(P_{12}\). Then exchange their roles. The unknown origins cancel, giving
\[
 2r_P\le\min(12\tau_P-4\tau_O,12\tau_O-4\tau_P),\qquad
 r_P\le4\tau_P-2|\tau_P-\tau_O|.
\]
Clock-rate differences decrease the distance allowed by these comparisons.

**Which two flashes to use?** For a point source let its direction be the unit vector from O to the emission point. For three unit vectors some pair has separation in vector norm at most \(\sqrt3\), since the three squared separations sum to nine minus the squared norm of the sum of the vectors. If a source is at O, take a pair containing it. We never need to know which pair the calculation selects. The books have opposite orders for all three pairs.

Write \(f\) for the difference between arrival times of that pair, with the sign giving the positive difference at P. Let Q be the receiver with the opposite order. The first report is no later than close 4 and the last is after close 11. Hence
\[
 f(P)-f(Q)>(7-D)(\tau_P+\tau_Q).
\]

**Why finite source distances matter.** On a ball of radius \(R\) about O, the range of \(f\) is at most \(2\sqrt3 R\). For plane fronts this follows by taking their difference. For point flashes, the two launch times drop out, leaving the difference of two Euclidean distances. Its maximum can be taken on the sphere by moving away from the source with the positive sign, since distance to the other source increases by at most the length moved. Exchange the signs for the minimum.

For two distinct boundary points X and Y, put \(e=(X-Y)/|X-Y|\) and take O as origin. For a source \(S\ne0\),
\[
 |X-S|-|Y-S|=
 \frac{-2|X-Y|\,S\cdot e}{|X-S|+|Y-S|}.
\]
The denominator is at least \(|X-Y||S|/R\). Apply the triangle inequality through \(S/|S|^2\) between \(X/R^2\) and \(Y/R^2\), using \(|X/R^2-S/|S|^2|=|X-S|/(R|S|)\). Thus each signed difference is bounded in magnitude by \(2R\) times the absolute direction projection. If the projections have the same sign their contributions subtract, costing at most \(2R\). Otherwise the absolute projections sum to at most the separation of the two directions. A source at O has zero difference. This proves the claimed range.

**Unequal rates.** Project the farther receiver radially into the smaller ball. Each distance changes by at most the length moved. Thus
\[
 f(P)-f(Q)\le 2\max(r_P,r_Q)+(2\sqrt3-2)\min(r_P,r_Q).
\]
At radii \(4\tau_P,4\tau_Q\) this upper bound equals
\(4\sqrt3(\tau_P+\tau_Q)+4(2-\sqrt3)|\tau_P-\tau_Q|\).
Reducing either radius reduces the bound by at least \(2\sqrt3-2\) times the reduction, even if the radii exchange order. The paths require a total reduction of at least \(2|\tau_P-\tau_Q|\). Consequently
\[
 f(P)-f(Q)\le4\sqrt3(\tau_P+\tau_Q)-(8\sqrt3-12)|\tau_P-\tau_Q|.
\]
Combining the bounds gives **\(D>7-4\sqrt3\)**. No common clock unit, background chart for the book addresses or assigned port angle enters the exclusion.

**What if every receipt is a steady proper tick?** Let \(a,b\) be the two recorded credit spans in a row of the table and let \(D_c\) bound the delay difference in local credits. Replace the lower bound by \(((a-D_c)\tau_P+(b-D_c)\tau_Q)/3\), allowing equality. Since \(|a-b|\le1\), the rate-difference term costs at most \(|\tau_P-\tau_Q|/6\), less than the saving above. Therefore
\[
 D_c\ge \min_{\rm pairs}(a+b)/2-12\sqrt3 .
\]
This requires at least 2.715 credits on Level 3 in both priorities and 1.715 credits on the bounded Level 202 preparation.

**How stable must a grouped clock be?** Allow each gap at each station to differ by at most a fraction \(\epsilon\le1/10\) from its own nominal length. In the distance bound take the twelve gaps at their longest and the four at their shortest. The coefficients 4 and 2 in the bound on \(r_P\) become \(A=4+8\epsilon\) and \(B=2-2\epsilon\). Since \((2\sqrt3-2)B\ge(2-\sqrt3)A\), the same calculation requires \(7(1-\epsilon)-D<\sqrt3 A\). With zero delay difference the exclusion holds through \(\epsilon=(7-4\sqrt3)/(7+8\sqrt3)\), about 0.344%. No such stability was independently measured.

## 2b · How little delay can reproduce the grouped reports?

For the grouped test the threshold is sharp. The following construction covers all 61 stations' first-report groups and the positive path comparisons between panel closes zero through eight. It makes no claim about the exact individual receipt dates, source station histories or missing paths.

Write the three observed groups as \(8+x,8+y,8-x-y\). The books give \(\max(|x|,|y|,|x+y|)\le4\). Set all steps to one in this example. Put the stations on a plane with position vector \(p\) having projections \(\lambda x,\lambda y,-\lambda(x+y)\) onto three unit directions 120 degrees apart. Thus
\[
 |p|^2=\tfrac43\lambda^2(x^2+xy+y^2).
\]
Choose \(0<\lambda<\sqrt3/2\). The same formula for differences makes spatial distances strictly less than the measured [first delays](MOVING.md) for distinct stations. All positive panel links therefore fit. The reader checks the actual marked launches and the 61,773 positive comparisons per recording, including self comparisons.

For a proposed allowance \(D>7-4\sqrt3\), take \(\lambda\) sufficiently close to \(\sqrt3/2\) that \(4(1-\lambda)<(1+D)/2\). For a label with group \(8+z\) choose a plane arrival at \(7.5-D/2+\lambda z\). Its allowed reporting interval overlaps the interior of that group. Equal groups permit a common report. Point flashes suffice too. A source at distance \(L>4\) in the opposite direction, launched \(L\) earlier, adds between zero and \(16/(2(L-4))\) to the plane arrival by rationalizing the distance difference. Choose \(L\) large enough for the remaining margin.

At \(D=1/10,\lambda=173/200,L=2000\) the guaranteed margin is \(299/49900\) step. The construction uses an assigned geometry. Distinguishing delay from a propagation effect requires an independent bound on reporting at these same stations. This result excludes a specific clock and signal interpretation. It does not establish gravity.

Run `python -IBS triangle.py` here. The reader pins the four [moving-panel archives](MOVING.md) by SHA-256. They use placement one, seed 1843, stock four except for the stock-two control. The original acquisition checked each full settlement under both traversals.
