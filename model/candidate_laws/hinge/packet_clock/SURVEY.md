# Can receivers infer depth from the same words that locate a repair?

[Plan and revisions](SURVEY_PLAN.md) · [Local reader](ranging.py) · [First measurements](survey.json) · [Three rings](rings.json) · [Blind test](blind_ranges.json) · [Simultaneous sources](SURVEY_PANELS.md)

**Nineteen Hinge stations can recover a plane even when the distance assigned to each kind of reading is unknown.** On this preparation every static Euclidean fit in at most three dimensions that assigns equal positive ranges to equal reports gives the same distances up to scale. The receivers recover 72 directed ranges missing from the original reports. On a new preparation those ranges predict all 72 ten-sample records up to an overall sign per record.

This is the settlement and free packet wave of [Hinge](../README.md), a candidate. The final law remains open. The result uses one regular patch, repeated preparations, a selected sector of the field and the stated assumptions on range. It leaves curved and time-dependent interpretations, other sectors and independent clocks open.

## 2a · What one station reads

Each release on Level 5 has 20,480 homes. Prepare a [periodic frame](RANGE.md) in a regular disk of radius 40 about 4095 from the first receipts of a pilot. Reverse one tree side. The law settles it, restoring the signs and launching one extra unit at each endpoint. Each endpoint lies in a different half of the local bipartite graph. Listen on the same half as the first endpoint. The receiver needs no comparison run. It counts its own complete incoming triples. Initially supply the parity that keeps the even ones. The sender and receiver are registered between releases.

Write $X_j$ for the sum at triple $2j$ in the received integer units. Use

$$
Y_j=X_j-12X_{j-1}+70X_{j-2}-972X_{j-3}+6561X_{j-4}.
$$

The [field recurrence](FIELD.md) cancels the undisturbed periodic record. The other endpoint contributes only at odd triples. On a stream with an initial zero residual, take the first nonzero $Y_j$ and read

$$
u=Y_{j+1}/Y_j,\qquad v=Y_{j+2}/Y_j .
$$

A common nonzero gain cancels. An absolute time origin does not enter. Refuse an incomplete reading. The pair is a report before assigning a range.

### Two checks from the field equation

Use the [doubled lattice](FIELD.md) only to calculate a prediction. A displacement in a sixty-degree sector has nonnegative integer components $a,b$ along adjacent directions. Write $n=a+b$. The first possible even response is at triple $4n$. The next two ratios should satisfy

$$
u=12n-6,\qquad v+12(u+12)-70=(n+1)(72n-30-16r),\qquad
r=\frac a{b+1}+\frac b{a+1}.
$$

To see this, write $B=A^2+3I$ for the two-step operator built from signed arrivals. On the doubled sites in the alternating frame $B^2=6I-T$ where $T$ sums the six triangular neighbours. Odd powers of $B$ between those sites vanish. The contribution at paired index $l$ before filtering is three times the corresponding entry of

$$
P_l=9^l T_l(1/3+2B/9),\qquad
P_0=I,\quad P_1=3I+2B,\quad
P_{l+1}=2(3I+2B)P_l-81P_{l-1},
$$

up to a fixed sign, with $T_l$ the Chebyshev polynomial. For $n>0$ the first entry at $l=2n$ comes from $B^{2n}$ and has a path factor $(-1)^n\binom{n}{a}$. At $l=2n+1$ the same power has coefficient ratio $6(2n+1)$. At $l=2n+2$ the two contributing powers are $B^{2n}$ and $B^{2n+2}$. Relative to the first coefficient they give

$$
36\binom{2n+2}{2}-81(2n+2)
+16\left[6(n+1)-\frac{(T^{n+1})_{z0}}{(T^n)_{z0}}\right].
$$

A walk with one extra triangular step has one sideways step in either direction and otherwise advances. The counts are $(n+1)!/((a-1)!(b+1)!)$ and the expression with $a,b$ exchanged, taking an impossible count as zero. Dividing by the shortest count gives $(n+1)r$. Applying the filter gives the two displayed ratios.

[Invert](ranging.py) for $n$ and $ab=(n+1)(n-r)/(r+2)$. Require two nonnegative integer roots with that sum and product. For the first forecast try the equilateral squared range $n^2-ab$. Below we test whether choosing it imposed the result.

### What three anchors predict

Use the [seven tree sides and six extra listeners](SURVEY_PLAN.md). After the first three releases, 4095, 3419 and 3751 form the reference triangle. Let $G$ be the two by two Gram matrix of its displacements from 4095, computed from the three squared ranges. For any listener the three anchor readings give its two inner products $p$ by polarization. Require that $p^T G^{-1}p$ equal its squared range from 4095. Use $G^{-1}p$ as its coordinates. Predict each withheld squared distance, then enumerate the ratio pairs on $3\le n\le6$ consistent with that number. Keep all ties.

The [two periodic preparations](survey.json) gave 36 correct reserved ratio pairs each, covering every eligible link from the four remaining transmitters. The twelve closer pairs on each preparation were too early for this reader and gave no answer. Those are outside the forecast band. The two blanks and the shifted parity gave no accepted in-band readings. The same seven repairs on unaligned pilot signs gave zero of 72 eligible answers. These results depend on the preparation.

## 2b · Timing alone fails a dimension test

Call the six outer stations of the original set $A_0,\ldots,A_5$ in cyclic order. A receiver reports $n=3$ to a neighbour around the ring and $n=6$ to every other ring member. Suppose each receiver maps front count to range by its own increasing function. Require reciprocal static ranges. Both the neighbour graph and its complement on distinct vertices are connected, so the two squared distances are common numbers $0<m<L$.

On the ring let $D$ be the squared distance matrix and $J$ the orthogonal projection away from the constant vector. For Euclidean points $-JDJ/2$ is the centred Gram matrix. On modes 1 and 5 of the six-cycle its eigenvalue is $L-m/2$. On modes 2 and 4 it is $m/2$. Thus **four** independent positive directions are necessary. This excludes every static Euclidean interpretation in at most three spatial dimensions with that timing calibration. Even errors strictly below $m/5$ per off-diagonal squared distance leave the four directions positive. The perturbation of the Gram matrix has norm at most half the largest absolute row sum of the distance errors.

The front here is the first departure of the selected component. A count of exchanges has not been calibrated as elapsed time. The exclusion concerns this proposed conversion to range.

## 2b · What equal reports alone force

Use [all nineteen releases](rings.json) on 14130213. The [blind reader](blind_ranges.py) replaces each distinct ratio pair by an arbitrary label, removes self readings and shuffles the stations. The **only** range assumption on labels is that equal labels on distinct homes have equal positive distances. Different labels may even have equal distance. Require one static Euclidean fit in dimension at most three.

The unique station with eighteen reports is the centre $O$. Its two classes have sizes six and twelve. Inside each class join pairs with that same label. The first six form one cycle $A$ and the twelve give two cycles $B,C$. Fix the arbitrary rotation and reflection of $A$. Check all 288 registrations of $B,C$ including interchange. Exactly one satisfies the comparison tests and gives a consistent table. Here is why the test determines distance even on the missing pairs.

### Each ring is a regular hexagon in a plane

The radial squared distance $m$ on each ring equals its adjacent squared distance. By cyclic equality write $y$ for a two-step chord squared and $x$ for an opposite chord squared. With $O$ as origin, polarization gives a circulant Gram matrix. Its eigenvalues in mode order are

| Modes | Eigenvalue |
|---|---:|
| 0 | $5m-y-x/2$ |
| 1 and 5 | $(x+y-m)/2$ |
| 2 and 4 | $(m+y-x)/2$ |
| 3 | $m-y+x/2$ |

All must be nonnegative and at most three can be positive, counting multiplicity. If $x+y=m$, modes 0, 2, 4 and 3 are positive since $x,y>0$. Hence $x+y>m$. Modes 2 and 4 must vanish, giving $x=m+y$. The two remaining simple eigenvalues are proportional to $3m-y$. They must both vanish. Thus $y=3m$, $x=4m$ and the rank is two. The Gram entries give a regular hexagon centred at $O$.

### The planes coincide

Between $A$ and $B$ the measured pairs are invariant under simultaneous cyclic shift. Each $B_i$ has reports to at least two linearly independent $A$ directions. These determine the projection of $B_i$ onto the plane of $A$. Its successor's projection is the same vector rotated by sixty degrees. Thus orthogonal projection from the plane of $B$ to that of $A$ intertwines the two sixty-degree rotations in the chosen orientations. In oriented orthonormal bases its matrix has the form $\left(\begin{smallmatrix}a&-b\\ b&a\end{smallmatrix}\right)$. It scales all lengths by one common factor. Two planes through $O$ in at most three dimensions share a line on which that factor is one. Projection therefore preserves the whole plane. The same argument applies to $C$.

### The relative scale and turn are fixed

Choose $OA_i=3$ as the unit convention. Use the bisector of $A_0,A_1$ as first axis. Write coordinates as $(\sqrt3\,p/2,q/2)$ and display only $(p,q)$. Then $A_0=(3,-3)$ and $A_1=(3,3)$. Equal radial classes on $B,C$ and equal reports from $B_0$ to $A_k$ and from $C_0$ to $A_{1-k}$ for $k=2,3,4,5$ make $B_0=(p,q)$ and $C_0=(p,-q)$. This uses the reflection of the two independent projections.

The $B_0,C_3$ report equals the $A_0,A_2$ report. Hence $3p^2=27$. The $B_0,A_4$ report equals the $B_0,B_3$ report. With $A_4=(-3,-3)$ this gives
$$
3p^2+q^2=12+6p+2q .
$$
For $p=-3$ there is no real solution. For $p=3$, $(q-1)^2=4$. The root $q=3$ puts $B_0$ at $C_1$, contradicting their positive reported distance. Thus $q=-1$. Rotating gives every position. Substitution checks all classes and agrees with the previous equilateral calibration. This establishes uniqueness of the ranges within the stated class, even though no range was assigned to a missing entry.

### Predict the words on the missing links

Before the new releases, compute $P_l$ from the scalar recurrence above, retaining only even powers of $B$ and evaluating their entries by triangular walks. In this patch each recovered squared distance determines a unique unordered step pair. This follows by enumerating $0\le a\le b$, $a+b\le6$. The next shell has minimum squared distance 37. Apply the same filter to predict the ten sums at even triples 10 through 28. The first sign of the local frame is free. One sign must work on the entire ten-entry vector. No gain fit is allowed.

On 14130215 the [new records](blind_ranges.json) agree for all 270 originally classified directions, all **72 earlier refusals** and all 19 self responses. When parity was hidden and the first word was removed on half of the distinct-site comparisons, trying both parities gave 270 unique correct reports, 72 refusals and zero ties.

These are finite predictions across different periodic preparations of the same regular patch. The response formula uses the field law and the measured equivalence classes. It makes no claim that every instrument must assign equal range to the same pair of ratios. In particular this experiment supplies neither a third positive spatial pivot for the [surface reconstruction](../../../../Lean/ObserverPatchHolography/EinsteinBranch/SurfaceHistoryReconstruction.lean#L78) nor a physical identification of the packet count with proper time.

[Panel comparison and replay commands](SURVEY_PANELS.md)
