# Four observers can recover the whole release

[Hinge](README.md) · [Detector](panel_readout.py) · [Reference words](records/reference_20.json) · [Inverse from the counts](REVERSALS.md) · [Scorecard](SCORECARD.md)

**2a and 2b.** On the 20-home reference screen, four neighbours can jointly predict the next five incoming triplets of all twenty homes. They need three triplets each, the side correspondence and the specified corner tree. They need no prior knowledge of the opening, the settled signs or which links reversed. The claim concerns the free packet service. The signed questions use additional randomness and memory.

## Five independent reconstructions of the same records

Use the home names in the reference file. The following five groups partition the homes. Each is connected. Each group uses only its own first 36 incoming integers, ordered by sender and local triplet number.

| Group | Homes | Homes with no signal path to this group by the second triplet |
|---|---|---|
| 1 | 0, 1, 2, 6 | 12, 13, 14, 17 |
| 2 | 3, 4, 7, 16 | 5, 13, 14, 19 |
| 3 | 5, 9, 15, 19 | 4, 7, 12, 17 |
| 4 | 8, 11, 12, 17 | 0, 1, 5, 19 |
| 5 | 10, 13, 14, 18 | 0, 1, 4, 7 |

On each of the two archived runs all five reconstructed all 30 opening signs, the settled signs and the 20 counts. The predictions agreed with all 300 later words per run. The five comparisons reuse the same words. The test pools records after delivery. It makes no claim that one home already possessed the other books or could communicate the forecast before the next arrival.

## Why every opening is covered

Settle any fixed sign convention on this graph, obtaining directed transport $A_{ij}$ from $j$ to $i$. The ratio of the actual settled signs to these signs is symmetric with product one around every face. Since the oriented graph tiles a sphere, the ratio is $g_i g_j$ for home signs $g$, unique up to one overall sign. Indeed the product along any path from a fixed root gives $g_i$, independent of path because facial cycles generate all cycles.

The first word from $j$ to $i$ equals $3g_i g_j A_{ij} q_j$ with $q_j\in\{3,4,5\}$ the count there. Its sign fixes $g_i g_j$. Set the first group member's $g$ to one and transport the other three within the group. Multiply each observed word by its receiver's $g_i$. The linear packet rule in these coordinates has the fixed signs $A$ and starts with the signed vector $z_j=g_j q_j$ repeated on each lane.

Let $M$ send those twenty unknowns to the 36 aligned readings. Its columns come from applying the integer rule three times to the twenty basis vectors. For **each** group the detector constructs an integer matrix $L$ by elimination and checks $LM=I$ modulo 11. Thus every component of $z$ is known modulo 11. All lie between −5 and 5, so these residues fix their exact values. Their signs give the complete chart and their magnitudes give the counts. The eligible links form paths and one odd cycle. [Inverting the counts](reversal_readout.py) gives the unique reversals, whose undoing gives the opening.

Two triplets cannot replace three here. On the blank, change the frame at one home in the last column by reversing every incident sign. The result is another settled blank. Both have the same counts and the chosen group has identical first two triplets. The third differs. The detector checks this control for every group.

## A3 on the free service

Take as feasible states all probability laws on histories produced by arbitrary opening signs with the fixed tree and packet service. The observation map to each group's three-triplet book is a bijection onto its allowed books by the preceding inverse. In particular each group alone separates these laws. Give each allowed book equal counting weight, without using any fitted frequencies. The references agree wherever the groups compare because each is the image of the same uniform law $U$ on the $2^{30}$ openings. For any positive weights, the sum of group divergences is
\[
 \sum_j w_j D(P_j\Vert U_j)=\left(\sum_j w_j\right)D(P\Vert U).
\]
Its unique minimum is the independent fair opening. This proves the finite optimum under uniform counting on the feasible books. It does not turn two archived seeds or a deterministic pseudorandom stream into an ensemble of independent fair signs. It leaves the reference for signed questions open.

## Connected correlations on the same sphere

Under that fair reference, condition on any one settled signing. Every subset of the eleven tree links is a possible reversal set, occurring once. Indeed reversing any such subset in the opening is undone by leaf elimination. Write $N$ for the unsigned cell-by-link incidence matrix and $b$ for the independent fair reversal bits. The release is $q=3\mathbf1+Nb$. For a matrix $D$ mapping counts to any selected sums of incoming words, let $W=Dq$. Then
\[
 \mathbb E W=D(3\mathbf1+N\mathbf1/2),\qquad
 \operatorname{Cov}(W)=DN N^t D^t/4.
\]
For normalized means divide each row by $3^{t+1}$ at ordinal $t$. The detector checks the entire 160 by 160 covariance of unscaled sums by enumerating all 2,048 histories on each archived signing. These are classical correlations of possible preparations on the contact graph. Commutators, a physical volume measure, and the propagation of a quantum field in a shared relativistic metric remain open.

Run `python -B -m model.candidate_laws.hinge.panel_readout` from the repository root.
