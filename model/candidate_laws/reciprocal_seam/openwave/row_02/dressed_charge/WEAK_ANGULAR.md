# Can rearranging the spectators lower the four-dimensional line?

**No.** With five D, four V, one U and two L, the lowest internal exchange price in the four-dimensional proper rotation type is exactly
$5-\sqrt{10}/2=3.418861\ldots$.
It occurs twice among the weak doublets. The [pair preparation](WEAK_PAIR.md) selects one copy. A second one has zero amplitude after averaging over spectator arrangements. The two give the same weak, rotation and energy readings.

[Integer certificate](weak_angular.py) · [Full-word witnesses](test_weak_angular.py) · [Pair rotation calculation](WEAK_ORBITAL.md)

## Which readings does the bound cover?

Use the replica at A 1553752664 and H 1553752688, mouths 0 and 3 of booking 79044661257994 on `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. At the receiver compare the whole twelve-port word under proper rotations. Resolve the four-dimensional component by the coherent rotation measurement. Keep all 83,160 words available, allowing arbitrary amplitudes on the 126 ways to place D on the nine spectator ports. No symmetry of the spectators, inversion sign or all-pair selection is required. Complementing V with D and U with L intertwines the same comparison on the opposite chamber.

Use unit gain on the thirty internal edges with all other contacts and faces parked. The receiver's generator is $K=\sum_{\rm edges}(I-S_{ij})/2$, where $S$ exchanges the complete labels. The bound is on the internal line read against the calibrated exchange reference. Subtract the blank's own line for an insertion comparison and account separately for the bridge work. Lower weak lines exist outside the specified rotation type. The proof uses exact matrices on replicas, with no counting error or inference of a free rest mass.

## Bounding large all-pair prices

Write $F_d=\sum_{\operatorname{dist}(i,j)=d}(I-S_{ij})$ for each of the three graph distances, counting unordered pairs once. Then $F_1=2K$. The all-pair sum $C=F_1+F_2+F_3$ commutes with every permutation. We will use $C\le(233/40)F_1$.

For a vertex and its five neighbours let $T$ sum the five incident terms. Let $B$ sum the sides of the neighbouring pentagon minus its diagonals. The check on six distinct labels gives $[T,B]=0$ and $5T^2-B^2\ge0$. It multiplies the factors $5T^2-B^2-rI$ for the nineteen nonnegative integers in `WHEEL` on one ordering, with result zero. Relabelling commutes with the matrices and reaches every ordering. The spectral theorem gives the inequality. A word with repeated labels lifts isometrically by summing uniformly over their distinct labellings. Since $T\ge0$, we have $-B\le\sqrt5\,T\le(9/4)T$. Every edge occurs twice as a side and twice as a spoke. Every distance-two pair occurs twice as a diagonal. Summing gives $F_2\le(13/4)F_1$.

On three positions put $A_{ij}=I-S_{ij}$. The matrix $M=6A_{01}+3A_{12}-2A_{02}$ satisfies $M^2=14M$, so it is positive. Take each ordered antipodal pair as endpoints, with the intermediate vertex any neighbour of the first endpoint. Each antipodal pair occurs ten times, every edge and every distance-two pair twice. This gives
$F_3\le(3F_1+3F_2/2)/5$ and proves the comparison. Thus $C\ge40$ implies $K\ge800/233>5-\sqrt{10}/2$ on the corresponding spectral subspace.

## Reducing the other prices to at most four sampled ports

Fix one word $e$. Its stabilizer has 368 orbits on the inventory. Two words agree up to that stabilizer exactly when their tables of counts by original and new label agree. The code counts the 66 exchanges from one representative per orbit. With the eighteen entries of `ROOTS` as $R$ it verifies $\prod_{r\in R}(C-rI)e=0$. Here and below $e$ also denotes the corresponding unit column. Transitivity and commutation extend this identity to every column.

For each choice of three ports sum all permutations fixing them individually. Sum over the choices to obtain $G_3$. For $G_2,G_4$ require the chosen set preserved as a whole. Each $G_n$ commutes with all permutations. Its column at $e$ counts the matches of the sampled labels, ordered for triples and by multiplicity for the other two sizes. Multiply each match by the factorials of the remaining label counts and, in the unordered case, also by the factorials of the sampled counts. Thus the range lies in sums of functions of those sampled labels.

For $r<40$ in $R$ put $B_r=\prod_{s\in R\setminus\{r\}}(C-sI)$. The exact check gives
$$
 B_r(18G_3+5G_4)e=b_r B_r e,\qquad
 B_{22}G_2e=8870400 B_{22}e .
$$
The seven positive $b_r$ in order are 3832012800, 609638400, 124185600, 78382080, 24883200, 8981280 and 8709120. These equalities extend by transitivity. On each price $r$ the operator $B_r$ is a nonzero scalar. Therefore all low columns come from ordered triples and unordered fours, and price 22 comes from unordered pairs. For each fixed pattern of sampled labels the map from amplitudes on position samples to the sum over matching samples intertwines every permutation. Hence it preserves the simultaneous $C,K$ and rotation projections. It suffices to bound the matrices on the position samples themselves.

## Exact angular comparison

Use the [twelve rotations](WEAK_ORBITAL.md#can-a-lower-line-pass-the-two-type-tests) preserving a set of three commuting half turns. Their invariant space retains one dimension per four-dimensional copy and the full constants under the proper rotation group. This follows from the five-coset representation, a constant plus the four-dimensional type. Add the sum of all sixty rotation matrices to $2K$ to make $H$. This raises the fully invariant columns by sixty and leaves the desired copies unchanged.

On the twelve-rotation orbits count every exchange and rotation from a representative. These matrices act on amplitudes per word, with the orbit sizes supplying the inner product. The polynomial $\det(tI+H-7I)$ has strictly positive coefficients after dividing out the stated powers of $(t+3)^2-10$.

| Sample | Orbits | Power | Remaining degree |
|---|---:|---:|---:|
| Unordered pair | 7 | 1 | 5 |
| Ordered triple | 110 | 3 | 104 |
| Unordered four | 45 | 1 | 43 |

The only price of $K$ at or below $7/2$ on these angular samples is $5-\sqrt{10}/2$. On the exact nullspace of $(H-10I)^2-10I$ the all-pair sum is 22 in every case. This proves the claimed lower bound and restricts equality to images of the single lowest pair copy.

## What the two copies measure

Let $w$ be an unordered pair amplitude on that copy, with zero row sums as in the [pair calculation](WEAK_ORBITAL.md#how-to-isolate-the-lines). Write $i$ for U, $j,k$ for L and $D$ for the five double sites. Two columns are
$$
 a=2w_{jk}-w_{ij}-w_{ik},\qquad
 b=\sum_{d\in D}(2w_{id}-w_{jd}-w_{kd}).
$$
Both sum to zero over the three choices of minority position, the weak doublet test. They exhaust the possible images. Indeed this test subtracts the mean over the minority choices. It removes terms on spectator pairs, leaves multiples of $a$ on pairs of singles, and leaves multiples of $b$ or the corresponding sum over vacancies on mixed pairs. The last two sums add to $a$ by the row sums.

Averaging $b$ over spectator arrangements gives $5a/9$. The full-word test constructs $a$ and $9b-5a$ with nonzero norms, verifies weak lowering and directly exchanges all thirty edges on both. The coefficients of $1$ and $1/\sqrt{10}$ are kept separately. Each construction intertwines permutations, so each nonzero image of the irreducible pair copy gives a complete four-dimensional copy. The two are orthogonal. A coherent projection onto the uniform spectator sum accepts the first with certainty and rejects the second. This extra reading distinguishes the two alternatives at identical price.

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.weak_angular
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_weak_angular.py
~~~
