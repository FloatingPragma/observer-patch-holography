# The same area change with opposite entropy slopes

**2a and 2b · OPH-15 and OW-26.** Keep observer 33's terminal clocks and the [nine circuits](BUDGETS.md). Let 0 compare its last payment first with 7 and then with 65. At balance a fixed positive average of midpoint areas with one gain can cancel the first pair’s entropy slope on **every variation preserving the mean work volumes separately at each outlet**. The weights use the measured entropy prices. The same budgets can fit any assignment of differences on that pair. The calibration fails on the other pair. Two changes on either clock suffice to see why.

[Signed books and surveys](budgets.json.gz) · [Exact replay](mixture.py) · [Reference prices](README.md) · [Single budgets](BUDGETS.md#why-varying-the-budget-cannot-give-stationarity)

[Naming the marking observer](TRIANGLE.md) lets a triangle survey recover the full pair’s price. [Keeping just internal contacts](INSIDE.md) instead gives a common conditional balance [on six clocks](THIRTY_EIGHT.md), with a [three-purchase counterexample](ROTATION.md) outside its domain.

## What the observers change

Use the 648-grant balanced circuit and eight changes of funding order at Level 2, seed 2026 with reversed priority. At each terminal payment by 33 keep its outlet and the latest numbered payments in the four books. Each outlet marks 108 purchases. On these very same marks read two regions.

* Use the pair of last doors at 0 and 7. The section passes through the midpoints of the four edges from this pair to 33 and 65.
* Use 0 and 65 instead. The four crossing edges now go to 7 and 33.

The second comparison changes which observer contributes the second inside report and which rays enter the section. There is no new purchase or reset. Use the same six squared work ranges from matched survey copies. Both sections bisect the tetrahedron in volume, since exchanging the two pairs of vertices gives a volume-preserving affine map interchanging the halves.

For each outlet call the [three closing settings](BUDGETS.md#what-changes-at-a-mark) $L,M,H$ in order of the first pair's reference weights. The two variations transfer $t/108$ of the marks from $L$ to $M$ and from $M$ to $H$, respectively. For either sign of $t$ mix the appropriate altered circuit into the reference with fraction $|t|$. These are changes of preparation frequencies.

| Reading | $L$ | $M$ | $H$ |
|---|---:|---:|---:|
| Reference weight $w=36p_*$ for 0 and 7 | 2 | 3 | 7 |
| Reference weight for 0 and 65 | 3 | 2 | 7 |
| Section for 0 and 7 at any budget $n$ | $A_L$ | $A_M$ | $A_H$ |
| Section for 0 and 65 at that budget | $A_M$ | $A_H$ | $A_L$ |

The top rows count each *inside outcome* on the reference clock, including occurrences at other settings. For the last two rows, write $(x,y,z,t,u,v)$ for the [scaled squared ranges](BUDGETS.md#why-varying-the-budget-cannot-give-stationarity). Moving one column right, cyclically, sends them to $(z,x,y,u,v,t)$. Thus the new edge 0–7 has the former length of 0–65. The opposite edge 33–65 has the former length of 7–33. The rotation matches all six lengths, carrying the chosen section with them. The reader checks budgets 1 through 18. Each additional block of 18 adds the same rotation-invariant vector $(30,30,30,36,36,36)$ by [restoration](BUDGETS.md#why-varying-the-budget-cannot-give-stationarity). In particular **both changes preserve the full distribution of volumes at every budget**, for either pair and either clock.

## An independent comparison of the two cuts

Use natural logarithms. Put $a=\ln(3/2)$, $b=\ln(7/3)$ and $p=a+b=\ln(7/2)$. The derivative of the pooled inside entropy is $\ln(w_{\rm from}/w_{\rm to})/108$ by the [finite first law](README.md#what-the-finite-theorem-now-gives). Ask whether it cancels a positive gain times the derivative of the mean section reading.

The **second change for 0 and 7** and the **first change for 0 and 65** give the same section difference $A_H-A_M$ at every budget on the same outlet. Their entropy derivatives are $-b/108$ and $+a/108$. Even allowing the positive gains to differ cannot reconcile these signs. This works for any common function evaluated at each mark from the whole list of budgeted areas and volumes, then averaged. It also holds for intrinsic readings of the congruent tetrahedra with the cut distinguished. A reader using named exterior rays or the identity of the clock vertex has more information.

With one common gain let $x,y$ be the gain times the first pair's two differences in the per-mark reading. In units of $1/108$ the four residuals of entropy plus gain times area are
$$
x-a,\qquad y-b,\qquad y+a,\qquad -x-y-p.
$$
An exact fit on 0 and 7 leaves $p,-2p$ on 0 and 65. More generally the first, second and fourth sum to $-2p$. Thus at least one absolute slope error is **at least $\ln(7/2)/162$ nats** per unit of $t$. This is sharp on these four changes even using one positive weighted mean of midpoint areas on both clocks. Take $x=a-2p/3$ and $y=b-2p/3$. The four residuals in the displayed units become $-2p/3,-2p/3,p/3,-2p/3$. The construction below realizes these differences at both outlets.

### A sharper bound when the end settings can be compared directly

The [new five-purchase exchanges](INSIDE.md#new-orders-including-one-failure) also realize $L$ to $H$ with the ordered terminal payments unchanged. Include these changes in the maximum. The first pair’s $L$ to $H$ residual is $x+y-p$. The second pair’s $M$ to $H$ residual is $-x-y-p$. Their sum is $-2p$, so the new sharp floor is $\ln(7/2)/108$ nats. Budget 18 alone attains it since all areas are constant there and no entropy price difference among these three settings exceeds $p$. This concerns the full last-door outcomes. The [internal contact calculation](INSIDE.md) counts different outcomes.

## Why an excellent fit on the first pair is possible

Write $B_n=(24n A_n)^2$. Any positive sum of $\sqrt{B_n}$ is a positive weighted mean of $A_n$ times one gain. Multiply the coefficients by $24n$, take their sum as the gain and normalize them to get the averaging weights.

For just the two changes at both outlets a fit uses budgets **3, 5 and 14**. Their $B_n$ triples on 0 and 7 are

| Budget | Outlet 0 | Outlet 1 |
|---|---|---|
| 3 | 95, 95, 120 | 95, 95, 120 |
| 5 | 360, 360, 360 | 280, 288, 280 |
| 14 | 2464, 2484, 2464 | 2688, 2688, 2688 |

Use coefficients $p/(\sqrt{120}-\sqrt{95})$, $a/(\sqrt{288}-\sqrt{280})$ and $a/(\sqrt{2484}-\sqrt{2464})$ respectively on $\sqrt{B_n}$. They give $x=a,y=b$ on both clocks. These budgets were chosen after inspecting the records.

### All changes preserving mean volumes

Allow any distribution over the 42 marked closing settings, normalized separately at each outlet. Require that the **mean work volume at each budget on each outlet** stay at its reference value. This is a family of survey constraints, stronger than fixing one mean. The argument also applies to any smaller family of admissible variations.

Group the settings by outlet and by identical six-range lists for budgets 1 through 18 up to a common cyclic permutation of the leaves. The replay finds 14 groups on each outlet. The volume at any budget is constant within a group by restoration. Conversely take just normalization and the thirteen mean volumes for budgets 1 through 8 and 10 through 14. On one representative per group these fourteen rows are independent on each outlet. Thus fixing these means fixes every group mass. Thirteen is minimal among lists of means forcing all fourteen masses for unrestricted distributions at that outlet, since the reference has positive mass throughout.

From each representative take differences to the other members of its group, giving $42-28=14$ differences over the two clocks together. Denote the column for $\sqrt{B_n}$ by $d_n$. Let $M$ have columns $d_n$ for budgets 1 through 17 except 3, 6 and 9. The replay proves that $M$ is invertible and $v=-M^{-1}d_3$ is strictly positive. Consequently **any** vector $z$ of desired differences is achievable with positive weights. Use $M^{-1}z+qv$ on the fourteen columns and $q$ on budget 3, choosing $q>0$ large enough. Fifteen columns are minimal for spanning all of $\mathbb R^{14}$ with positive sums. Fourteen would either be dependent or form a basis whose positive sums miss its negatives.

For the first pair choose $z$ to be the differences of $\ln w$ between settings. The resulting weighted reading differs from $\ln w$ only by constants within groups. Their means are fixed. Thus its derivative cancels the entropy derivative on every such change through balance. For finite changes the sum drops by exactly the relative entropy of the inside distribution from its reference. For the sharp error test above assign the values $0,x,x+y$ on $L,M,H$ at each outlet and take differences, assigning zero elsewhere. The same construction applies.

### Exact checks

The volume rows can omit a common scale per budget. The replay uses the square root of the determinant of the doubled radial Gram matrix scaled by $3n$. It rounds each square root down to a multiple of $10^{-9}$ by integer square root. Each matrix entry, including a difference of two such readings, has absolute error at most $10^{-9}$.

The rational inverses of the rounded volume matrices have maximum absolute row sum below 50,000. For $M$ this bound is 30. In each case multiplying by the row error bound $14\cdot10^{-9}$ gives less than one, proving invertibility of the true matrix by the geometric series. For the rounded solve $\tilde v$ every component lies between $0.70$ and $3$. Substitution in the exact system bounds the maximum solution error by
$$
\frac{30(1+14\cdot3)}{10^9-14\cdot30}<0.01.
$$

Run `python3 -IBS mixture.py` here. The replay uses the [original surveys and funding circuits](budgets.py). The two regions were compared retrospectively. The ability to fit arbitrary differences means that positivity alone gives no independent area prediction on the first pair. The failed transfer concerns the selected inside entropy, the admitted order changes and a common rule for reading the cut. Identifying the physical bulk entropy, proper area, volume constraint and gain remains open.
