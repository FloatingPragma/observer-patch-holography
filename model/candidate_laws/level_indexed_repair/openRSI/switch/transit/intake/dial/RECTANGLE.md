# Four readings at 233 constrain two waits at 110

**2b · bounded Level 202 · q97 · seed 1477.** At 110, two successive waits can vary independently on purchase B even after every payment and every local order has been checked. A reader who started empty, 233, can constrain their **sum** with four dates on its own clock. We give the exact range after this comparison. Even the complete books of all 79 newly occupied readers, dated entry by entry, can agree across alternatives inside that range.

[Signed books and preparation](../CLOCK.md#what-was-measured) · [Which payments count](EDGE.md) · [Integer certificates](corners.csv) · [Replay](rectangle.py)

## The test

Use the two purchases A and B after 18's credit 57, each at both priorities of 27. Use the [expanded payment comparison](EDGE.md#how-much-can-the-newly-occupied-readers-tell-110). A first-service payment from one intake close to another has a positive delay that repeats on the same directed contact within the purchase. Preserve strict local order and issue before delivery. Allow a constant positive scale per observer, arbitrary origins and separate delays per purchase.

The signed books give the matches and the order. **The independent duration readings below are proposed measurements.** A date assignment expresses the timing hypothesis. A scheduler step supplies no reading.

Write $[a,b]_u$ for the duration from intake close $a$ to close $b$ on observer $u$'s clock. At 110 use lifetime credits. At 233 count from the cut. Compare

$$
\alpha=\frac{[29,30]_{110}}{[21,22]_{110}},\quad
\gamma=\frac{[28,29]_{110}}{[21,22]_{110}},\qquad
P=10\frac{[2,3]_{233}}{[3,5]_{233}},\quad
Q=10\frac{[5,6]_{233}}{[3,5]_{233}}.
$$

Define $z=\alpha-1$ on both purchases and $s=\gamma-36$ on B. Read $w=25-P$ at 233. Use the constants in the table.

| Purchase | Before asking 233 | $L$ | $n$ | Allowed $w$ |
|---|---|---|---:|---|
| A | $0<\alpha<4$, $\gamma=39$ | $z$ | 91 | $0<w<3$ |
| B | $0<\alpha<4$, $34<\gamma<37$ | $z+s$ | 86 | $0<w<2$ |

**Keep exactly the points satisfying the table and**
$$
Q-n-4 < L < Q-n-w.
$$
If none remain, the readings reject this calibration. The width of this last interval is $4-w$. The table can narrow it further.

* On B, $P=24,Q=88$ gives $35<\alpha+\gamma<38$. The pairs $(1,36)$, $(2,35)$ and $(1,35)$ can share every dated entry of all 79 new readers. To separate them, use [three successive intervals at 3](EDGE.md#an-independent-reading-at-a-resident). The sum of the first two divided by eight gives one round. The first interval in rounds is $7+s$ and the third is $27+z+s$.
* Without a prescribed reading at 233, any finite family in the table's open range can share all those dates **exactly when** its largest and smallest $L$ differ by less than four. Choose $w$ small enough, then $Q$ so that the interval contains them all. A difference of four already precludes agreement at 233 alone. On A every finite family passes this test.

The agreement here is an existence result. Particular additional dates could narrow the range. Directed delays can vary between candidate calibrations. We do not fix the prices of all contacts touching the new readers.

## A test of the autonomous clock on A

The [uninterrupted clock](README.md#the-last-three-readings-test-the-calibration) at 5 with 231 dimensions and frequency span below $152/77$ turns per round requires $z=1$. It has a joint fit with 240 dimensions at 0. A family of faster clocks at both early minima instead allows $z=1/(1315+5698j)$ for any integer $j\ge0$.

| Hypothetical report from 233 | Narrow band at 5 | Faster family |
|---|---|---|
| $P=24,\ Q=92.5$ | Excluded | All fit |
| $P=24,\ Q=95.5$ | Fits | All excluded |

These decisions survive absolute errors of at most $0.2$ on each of $P,Q$, including any error in the shared denominator. In the first case the upper bound on $z$ is at most $0.9$. In the second the lower bound is at least $0.3$. Both comparisons require the same directed delay premise as the clock test, extended to the new readers. Neither report has been observed.

## Why the inequalities are necessary

Use comparable units for this proof. Let $R=d_{0,5}+d_{5,0}$. The [matched sums](EDGE.md) give $[21,22]_{110}=R$, $[3,5]_{233}=10R$ and the expressions for $\alpha,\gamma$ in terms of those payments. The [upper bound at 110](README.md#which-dates-do-the-payments-fix) holds on both purchases since $[35,36]_{56}+[21,22]_{83}=(3-z)R$. On B the two gaps $[25,26]_1+[32,33]_2$ sum to $(2+s)R$ and $[161,162]_3=(1-s)R$.

Divide all the following gaps by $R$ and denote the resulting values by $g_u(a,b)$. Subtracting payment paths gives

$$
\begin{aligned}
w &=g_{149}(9,10)=25-P, \\
h &=g_{190}(6,7), \qquad h+w=g_{149}(12,13), \\
Q &= n+L+h+w,\\
4-h-w &=g_{145}(13,14)+(d_{149,186}+d_{186,149})/R.
\end{aligned}
$$

On A, $3-w=g_{227}(10,11)+g_{52}(65,66)$. On B, $2-w=g_{227}(10,11)$. Strict order and positive prices give all the bounds. To check each identity the replay sums along a spanning tree in each connected component. Each additional edge gives an equation on directed prices. Integer elimination against those equations verifies the identities without estimating a price.

## Why every remaining point works

First allow equality in all the inequalities, including the orders and the prices. Put $t=Q-n-w$. At fixed $(w,t)$ the desired set is a box cut by one plane,

$$
-1\le z\le3,\quad -2\le s\le1,\quad 0\le h\le4-w,\qquad z+s+h=t.
$$

On A omit $s$ throughout. We construct weak assignments for every point in this section with the **same dates for the 321 entries of the 79 new readers**.

1. A vertex of the section fixes all but one coordinate of the box to endpoints. The remaining coordinate follows by subtraction. Its formula is affine in $(w,t)$ until it hits an endpoint. Thus the changes occur on the lines $t=l$ and $t=l+4-w$, where $l$ runs over the corner sums of the $z,s$ rectangle. On A use the endpoints of $z$.
2. Cut the allowed strip for $w$ by these lines. At every vertex of this subdivision the replay constructs dates simultaneously for all vertices of the corresponding section. There are seven subdivision vertices on A and sixteen on B, requiring ten and 48 weak assignments per priority respectively. The two interior crossings on B are $(1,0)$ and $(1,4)$.
3. Inside a cell, express $(w,t)$ as a convex combination of its vertices. Use the same coefficients for each affine section vertex, continuing the formula onto the cell boundary. The limiting point there is still a section vertex, possibly shared by several formulas. This gives a common set of new readers' dates for all vertices of the section. Interpolate within that section to obtain every point. All order and payment constraints are linear.

**Restore strict inequalities.** A strict solution with equal positive delays has $z=0$, $s=0$ on B and $w=h=1$. Normalize every assignment to the same $R$. Given any compact family of desired interior points at fixed $(w,t)$, move them all slightly away from this strict solution by the same factor. They still obey the closed bounds and still have a common pair of parameters, now slightly displaced. Apply the weak construction there. Mix each result with the same small share of the strict solution. This returns the original parameters and points, makes every required inequality strict and leaves the new readers' dates identical across the family. This argument includes a single point. It makes no claim of a single strict timetable for the entire open section.

## Checking the certificates

Run `python3 -IBS rectangle.py` here. The [CSV](corners.csv) gives directed delays in units with $R=8$. Unlisted contacts have delay four. On A the unused column $s$ is zero. A linear optimization search supplied candidate delays. The replay uses only integers and the standard library.

For each group of assignments with the same purchase and $(w,t)$, the reader identifies all copies of each new reader's entry. It assigns offsets by following the payment equations in either direction. It then raises component origins until all lower bounds from the recorded orders hold. Finally it checks every payment, order, reported ratio and shared date directly. A includes 9,893 entries and 4,846 payment equations. B includes 9,801 entries and 4,801 equations. Each uses 520 directed contacts. The signed archives are checked by digest. The replay also checks the strict equal-delay control separately.

These comparisons test an elapsed-time calibration. They leave the physical origin of the clock scale and the link to distance, area and gravity open.
