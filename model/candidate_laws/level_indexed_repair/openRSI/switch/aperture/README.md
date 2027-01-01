# The shape changes while B's section stays fixed

**2a and 2b · OW-26 · Bounded Level 202.** A, B and C keep all their direct contacts. Two arrangements further out give the same work volume and the same midpoint section at B. B’s three-door entropy increases by **1.5143 millionths of a nat**. If its neighbours share both their last doors first, the information B adds increases by **1.7279 millionths**. Either difference survives any common additive correction depending only on this area and volume.

[Predictions before acquisition](PLAN.md) · [First tour](tour1.gz) · [Second tour](tour2.gz) · [Measurement replay](books.py) · [Exact comparisons](check.py)

## What the readers did

Start with one resident per worker. Source T (1) gets 17,200,000 extra units once. No further grants. The approach is T–6–19–P, with P at 8. A (3) counts receipts from P. B (0) and C (5) match by payment order. A can pay P, B or 10. B can pay A, C or the collector. C can pay B, 14 or the collector. The selected exits are A to P and the two collector doors. Each outer tree continues through the same initial contact, 10 or 14. The [two ten-worker exteriors](PLAN.md) were chosen to make the determinants equal.

Before each entrance take the last numbered issue of every worker beyond P. Verify that the previous trip has cleared. Follow last issues from each reader to P or a collector. Count paths ending at each selected exit. Also count direct exit choices at the same registered cut. No common time is assigned to the issues.

| At A's entrances | First | Second |
|---|---:|---:|
| Total receipts from P | 377,159 | 379,069 |
| Distinct thirteen-door reports from entrance 8,193 to the repeat | 309,894 | 302,496 |
| A to P during the tour | 138,655 | 138,655 |
| B to A during the tour | 53,130 | 52,965 |
| T's receipts in the matched feeder words | 2,063,187 | 2,004,003 |
| Net units spent by T in those words | 14,132,415 | 13,725,525 |
| All three selected exits at a cut | 20,735 | 20,240 |
| A and C selected at a cut | 62,205 | 60,720 |

Both runs give the [forecast nine path counts](PLAN.md) exactly. The [shorter feeder](short2.gz) produces an overlap on the second layout at entrance 2,463 of 3,461. [The first short control](short1.gz) has none in 3,444. Neither has a complete tour.

## What geometry do the records support?

Call the frequencies of all three exits and each opposite pair $\Delta,p_{bc},p_{ac},p_{ab}$. The [work ruler][work] uses the terminal frequency matrix as the Gram matrix $G$ for displacements from an auxiliary ground O. The readers test the determinant and all three principal two-by-two minors independently by counting direct exits. Put $a=p_{bc}/\Delta$ and $c=p_{ab}/\Delta$. They find
$$
 G=\Delta\begin{pmatrix}3c-1&c&1\\c&ac&a\\1&a&3a-1\end{pmatrix},
 \qquad G^{-1}=\begin{pmatrix}a&-1&0\\-1&3&-1\\0&-1&c\end{pmatrix}.
$$

| Quantity | First | Second |
|---|---:|---:|
| $a$ | 144/55 | 141/55 |
| $c$ | 966/377 | 963/368 |
| $\det G=\Delta=1/(3ac-a-c)$ | 55/822 | 55/822 |
| $64$ times B's squared section area $=p_{ac}$ | 55/274 | 55/274 |

The tetrahedron O,A,B,C has squared volume $\Delta/36$. The midpoints of B's incident edges cut off one eighth of it. The sum of the six squared edges is $\Delta(3ac+7a+7c-8)$. Since $a+c$ changes by $-243/7630480$ at fixed $\Delta$, a permutation of the vertices cannot explain the change. [Projecting O into a chart of readers](../GROUND.md) can alter the volume.

**A check from A alone.** On a complete return of the doors put $n$ for the entrances, $m$ for replies from B and $r$ for A's issues to P. Whole turns imply C pays B $3m-r$ times. Solve the turn balances by eliminating the exterior trees. The first column of $G$ gives the A,B,C turns per entrance, so
$$
 \Delta=(3m-r)/n,\qquad c=m/(3m-r),\qquad a=(n+m)/r.
$$
These local counts predict the other readers' terminal and sectional results given the specified tree class and a complete tour.

## Why the exterior works

Root the tree at A. At a cleared entrance the last issues cannot point at one another across an edge. Following last issues strictly increases their order until a terminal exit. For the rooted subtree at $i$ let $D_i$ count allowed assignments and $F_i$ count those in which $i$ points to its parent. With two daughter branches use $(D,F)=(1,0)$ for an empty branch. Then
$$
 F_i=D_1D_2,\qquad D_i=3D_1D_2-F_1D_2-D_1F_2 .
$$
This counts all choices except mutual payments. It also expands the determinant of the tree matrix with diagonal three and entries minus one across each edge. Its inverse entry at the root is $F_i/D_i$ by the cofactor formula. Eliminating the outer branches at 10 and 14 thus gives $a=3-F_{10}/D_{10}$ and $c=3-F_{14}/D_{14}$.

Every returning sequence must have whole turns satisfying $L t=n e_A$ for the full tree matrix $L$. The greatest common divisor of the root column of its adjugate is one in both cases. To check recursively, the column consists of $D_1D_2$ at the root and the daughter columns multiplied by the opposite determinant. Each daughter's divisor divides its determinant by $L\operatorname{adj}L=(\det L)I$. The parent divisor is therefore $\gcd(g_1D_2,g_2D_1)$ with empty divisor one. Hence $D_A$ divides $n$. There are at most $D_A$ allowed reports. A first recurrence therefore visits all of them once. The replay checks distinctness and return directly.

Let $X,Z$ mark an issue to 10 and 14 respectively. Of the $D_i$ assignments in a branch only $D_i-F_i$ remain allowed when the neighbouring reader points in. Each legal central triple therefore occurs
$$
 D_{10}D_{14}(a-2)^X(c-2)^Z
$$
times. Summing paths and pairs in these 21 triples gives $G$ and the area factors. Every entrance has equal weight.

## The entropy test

B's last issues to A, its exit and C have counts $(85974,139104,84816)$ and $(82818,135783,83895)$. The respective probabilities are
$$
 \Delta\big((a-1)c,\ ac,\ a(c-1)\big).
$$
At fixed $\Delta$ the largest probability $ac\Delta$ increases strictly with $a+c$. The smallest decreases strictly. Indeed on $a>c$ it is $a(c-1)\Delta$ with derivative $\Delta[(1+c')/3-1]<0$ with respect to $a$, and $a+c$ increases there. The other side exchanges the labels. Thus Shannon entropy decreases with the asymmetry by strict concavity. The exact replay bounds the logarithms by a rational series with remainder. The small change is resolved on the full census.

Condition on A and C’s last doors. Each allowed B door is equally represented. The frequencies of having one, two or three choices are $\Delta$, $2(a+c-2)\Delta$ and $3(a-1)(c-1)\Delta$. Consequently the conditional entropy changes by $2\Delta\log(2/3)$ times the change of $a+c$. This prediction uses no internal transition or random draw at B.

A's entropy falls by 0.00609018 nats while its section shrinks. C's rises by 0.00613486 while its section grows. Each would require a negative area conversion to equate the two generalized entropies at that reader. These checks concern a candidate work ruler and particular records. The two exterior trees differ. Requiring the same ceiling and saturation on both is a further assumption. See [a test on one fixed set of contacts](../control_path/README.md).

## Trip separation and replay

A cleared trip has one moving unit. Before the first repeated use of a directed door, a non-root worker receives at most once from each neighbour. A receives the entrance and at most one from each child. Hence no door can repeat. The twelve edges cost at most 24 transfers and the final exit one. A return to P occurs at an odd service offset from 1 to 25 inclusive.

The [reader](books.py) exhausts these thirteen offsets and the case with no return. After the initial idle lane and 34 further half-services the first payment to A leaves 6,19,P clear and the T,6,19,P hands at 1,1,0,0. At every subsequent launch while T has at least 63 extra units, the same hands and cleared feeder recur. A return gives 26 half-services until the next launch and no return gives 42. Neither can overlap the trip. T's recorded receipts and net expenditures over the corresponding words are respectively 5 and 34, or 8 and 55. Thus T counts $8n-3r$ receipts and spends $55n-21r$. The half-services check separation only. They have no elapsed-time interpretation.

Run `python3 -IBS check.py` here. It checks every archived byte against the local service and matching reader, including the remaining tail with a direct replay, then scores the predictions. Each compressed file has a JSON header followed by the books in the specified order and lengths. Run `python3 -IB acquire.py` with NumPy and a C compiler to regenerate them with both native traversals. The acquisition trims idle register slots above the largest used home pair and retains the original addresses. No unselected register has stock or a working contact. [Law](../../../SPEC.md)

[work]: ../../../experiments/tidal_shape/reply_area/README.md
