# Predicting the last contact from work

**2a and 2b · [The two forecasts](README.md)**

From each neighbour $j$ trace the unique undirected path to the centre on the reported last payments. Which neighbour $i$ supplies its final contact? The frequencies are a full matrix, including paths that approach through another neighbour. Work purchases on copies predict every entry. Conversely, path counts predict a directional area in the registered work survey.

## Records and clocks

The example was selected by searching for equal work determinants and different sums of second minors. The forecasts of 242,208 triples at both centres, the two pair sums, 14,080 extra exclusions and the reversal between immediate and full reports were calculated before checking the service tapes. The single-answer test is a follow-up on those tapes.

Use [this fixture](acquire.py). Take the induced contacts in the normal priority Level 202 opening at seed 1492. Keep their numbering. Route each omitted payment to collection through its own door. Here are the positions used in the code.

| Position | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Observer | 0 | 3 | 10 | 25 | 12 | 5 | 8 | 19 | 21 | 36 | 23 | 40 | 42 | 14 | 29 | 7 | 18 | 9 | 2 |

Positions 0 through 5 make a ring. The first fifteen form the core. The last four form the feeder, attached at position 0. Start with one resident apiece plus 76,000,000 at position 18. Observer 0 records 1,698,139 receipts from observer 7. Compare last issues immediately before receipts 513 through $512+N$, $N=1\,566\,624$. These are receipt ordinals. No elapsed-time conversion is assumed.

The [native watcher](../paired/native_cuts.py) sees zero outstanding core units before **every** entrance in both traversal orders. This is a substrate check. On the books match each receipt to the next issue of that sender along the same directed contact, by ordinal. Follow the one extra unit until collection or exit to the feeder. Each visited worker first receives it, then issues it. [The replay](read.py) consumes every signed core word, checks every next numbered door and verifies all fifteen have issued before the first retained cut. No observation of a scheduler clock enters that match.

## Why these counts are exact

Identify all core exits, including the one to the feeder, with a single root for the duration of each trip. Keep parallel exits distinct. At the first retained cut every last issue leads eventually to the root. This persists after each trip. A cycle of untouched last doors would have existed before. A cycle with any touched door is impossible since each touched successor on a cycle would have had to issue later.

Write $L=3I-A$ for the core contact matrix, with $A$ the ordinary adjacency. There are $\det L=N$ rooted lists. Expand each row as the sum of three choices $e_i^T-e_j^T$, with zero at the root. A cycle makes the determinant zero, and each rooted choice gives a unit triangular determinant in distance order. The reader takes this determinant over rationals, checks that all $N$ observed lists are distinct and verifies the next list repeats the first. Hence every rooted list appears once. This gives the uniform law on this census without randomizing the opening. Partial circuits need separate evidence.

## Work readings

After settlement fork the same opening with the feeder still connected. Count additional signed receipts and issues on each observer's own book. The reference buys one unit at position 0. A second copy buys 1,274,802 there. Each further copy buys $N$ at one position $j$ among 1, 2, 3, 4, 6, 7, 8 and 12 plus a specified amount at 0. Include all actual returns from position 15 when counting the inlet. Each comparison copy receives $N+1$ at that inlet including the direct funding. The reference receives one.

The [budgets](acquire.py) were calibrated. For planning only, allow $N+1$ at 0, count how much would return from 15 if routed away, and subtract that count from the direct funding. Trying $N$ first left some copies short. The final test keeps the actual connection and verifies the returns. One less unit of direct funding on the second copy yields just $N-1$ including returns and unequal issue differences across the three doors at nine workers.

Subtract reference from second copy for column 0 and second copy from each further copy for column $j$. At every worker the three outgoing differences coincide. Divide **one door's** difference by $N$ to obtain $M_{ij}$. Signed balance at each worker gives $LM_{\cdot j}=e_j$, fixing each purchased column. At centre $c$, with the specified neighbours, take
$$
G_{ij}=M_{ij}-M_{ic}-M_{cj}+M_{cc}.
$$
This is the work Gram matrix for unit contact contrasts. The reader checks both signs of every internal payment on the forks and checks the issue residues against the settled doors.

## Path counts including mixed minors

The [transfer current theorem of Burton and Pemantle](https://math.bme.hu/~balint/oktatas/perkolacio/percolation_papers/burton_pemantle.pdf) suggests using the marked contacts for principal minors. The following argument also supplies the other entries needed for the path prediction.

Let $B$ be the reduced incidence matrix with one column per edge, oriented towards $c$ on the three contacts. Write $B_*$ for these columns. Then $BB^T=L$ and $G=B_*^TL^{-1}B_*$. Each rooted list gives a spanning tree $T$. Put $P_{ij}=1$ if the path starting at neighbour $j$ uses contact $i$ last on its way to $c$, otherwise zero. These are the rows of $B_T^{-1}B_*$ for the contacts in the tree, filled with zero rows for absent contacts. Indeed unit flow follows the unique path and crosses a selected contact only in its final step, with positive sign.

For ordered contact subsets $I,J$ of size $r$, add $t B_J$ to columns $I$ to get $B'$. Divide $\det(B'B^T)$ by $\det L$. The determinant lemma makes the coefficient of $t^r$ equal to $\det G[I,J]$. By Cauchy–Binet only trees contribute since the second factor is unchanged. Each tree contributes its original squared determinant 1 times the determinant ratio for the replaced columns. Its coefficient at order $r$ is zero for an absent row in $I$ and otherwise $\det P[I,J]$. Thus
$$
\mathbb E\det P[I,J]=\det G[I,J].
$$
In particular $\mathbb EP=G$ and $\mathbb E\operatorname{cof}P=\operatorname{cof}G=C$. Symmetry is a prediction of the uniform census. For example here is $NP$ averaged at observer 25, and the corresponding cofactor sum.

$$
NG=\begin{pmatrix}965984&293504&307136\\293504&925088&348032\\307136&348032&911456\end{pmatrix},
\qquad
NC=\begin{pmatrix}460896&-102528&-116160\\-102528&501792&-157056\\-116160&-157056&515424\end{pmatrix}.
$$

**Control.** If a neighbour's chain reaches the centre, record the last step. Otherwise the tree path uses the centre's own payee. Off the ring a branch cannot re-enter across a second edge, so the three other ring reports at positions 0, 1 and 5 suffice along with each local panel. Assigning every absent contact to the centre's payee without tracing the loop gives 314,176 instead of 307,136 for row 3, column 1 at 25. The reverse entry stays 307,136. At 8 this shortcut succeeds.

## One directional reading

For a unit vector $w$, give a three-contact cut score 1. With two marks and missing contact $i$ ending via $j$ give score $(w_i-w_j)^2/2$. Give every other cut zero. The mean is $w^TCw$. Indeed a two-mark cofactor has just $+1$ at $(i,i)$ and $-1$ at $(i,j)$, and the two opposite off-diagonal counts agree by symmetry. This uses the full path census. [A complete Level 0 control](SPHERE.md) shows how the symmetry and even the scalar test can fail on a different preparation.

In work coordinates take the registered ellipsoid as the image of the unit ball by $F=O\sqrt G$ for orthogonal $O$. Its projected area normal to $Ow$ is $\pi\sqrt{w^TCw}$, by the two-dimensional determinant of the projected map. Its radial extent there is $\sqrt{V/(w^TCw)}$. The product is $\pi\sqrt V$ in these units. This predicts the directional statistic from payment paths alone once the survey convention is adopted. Actual proper ranges and the shape of a physical boundary have yet to be obtained from independent observations.
