# Two checks on the sign preparation

**2a · Which readings admit a qubit state?** Observer 1028 on complete Level 4 or 32674306 on either Level 202 collar reads the product on its [third receipt](../../../README.md). On separate copies of one preparation, ask whether setting **3** gives plus half the time and settings **5 and 6** give plus equally often. On the following domain these two checks are necessary and sufficient for all eight frequencies to fit the calibrated qubit measurements.

Keep the straight writer and take any mixture of the [six split distributions](../../../completed/PUBLIC.md#why-two-settings-suffice) for Z, L, R, M, N and T. Fix only the frequencies of which pairs disagree. Allow **any** distribution of the initial sign product conditional on the split. For questions sensitive to individual signs, retain the four equally counted orientations of each product. All fractions are exact census readings.

The result survives adding the three further distributions obtained by turning T. The checker recovers one turn from the measured products at settings 0, 1, 2 and 4 in exchanged order and verifies all eight settings. It permutes the five splits and takes $(u_1,u_2,u_3)$ below to $(u_1,-u_3,u_2)$. The first five distributions permute among themselves. Successive turns here mean new enrollments of the recorded straight tickets. Repeated action on one signal is a separate premise.

## Why the checks suffice

Use capital letters for signed means. In setting order write them as $Z,L,R,D,M,B,C,N$. Each ticket on splits 1, 2, 5, 6 or 7 obeys

$$
Z+L+R=Z+M+N=-D,\qquad B+C=Z+D.
$$

Thus $D=0$ and $B=C$ give all the [linear relations](../../../PROOF.md) including $B=C=Z/2$. Set $u=(Z,L-R,M-N)$. The candidate Bloch vector is $(u_1,u_2/\sqrt3,u_3/\sqrt3)$. It remains to prove its squared length is at most one.

At split $v$ let $w_v$ be the fraction of all tickets there with positive initial product minus the fraction there with negative initial product. The product at setting $s$ multiplies the initial sign by $(-1)^{s\cdot v}$ using bit vectors. The eight sign columns are orthogonal, so inversion gives

$$
8w=A u,\qquad
A=\begin{pmatrix}
1&-1&1\\1&1&1\\1&-1&-1\\1&1&-1\\4&0&0
\end{pmatrix}.
$$

Let $f$ be the vector of unsigned split frequencies. Require $|(A u)_v|\le 8f_v$ for every split. These inequalities are exact since the two masses at a split are $(f_v\pm w_v)/2$.

The [exact check](check.py) enumerates the vertices in $u$ and the mixture weights together. With $n$ strictly positive weights there are $n+2$ free coordinates. At a vertex that many independent split inequalities must be tight. Each split has positive frequency, so at most one sign can be tight per split. This leaves $n\le3$. The squared length is convex, so the maximum occurs at a vertex. Setting the extra weights to zero gives the original six as a face.

| Distributions | Positive weights | Vertices | Largest squared length |
|---|---:|---:|---:|
| Six | 1 | 52 | 1 |
| Six | 2 | 6 | 5/6 |
| Nine | 1 | 94 | 1 |
| Nine | 2 | 16 | 15/16 |
| Either | 3 | 0 | — |

Strict convexity in $u$ leaves only the twelve original poles at length one on the first domain and eighteen on the second. For any outcome channel with the same average $p$ over orientations and both signs at each split, write $g_v$ for half the difference between its two sign averages. Its probability is $p+g\cdot w$. The same vector therefore predicts every such channel from the same three coordinates.

## What could fail

All four [timing preparations](../../../../../../two_returns/orbit/source/DETECTOR.md) have L's split frequencies. The first two pass with squared length 2/3. The last two fail at setting 3. The translation from source records to tickets is supplied.

* Keep L's split distribution. With all products negative, settings 5 and 6 agree but setting 3 gives plus on 3/4. With positive products only at split 1, setting 3 is fair but the plus fractions at 5 and 6 differ by 1/2.
* Take splits 1, 2, 5, 6 equally with products minus, plus, minus, plus. Both checks pass, but L always gives plus and R always gives minus. The squared length is 4/3. This [control](../PLAN.md) drops split 7, which has positive weight in every admitted mixture.

Run `python3 -IBS check.py` here. It recovers the six enrollments and the timing pools from the [earlier reader](../../read.py), checks both gate orders on all three mounts and solves the vertex systems in rational arithmetic. The law permits other preparations. Why a physical source would select this domain remains open.
