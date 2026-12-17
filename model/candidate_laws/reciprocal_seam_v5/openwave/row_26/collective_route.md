# How many deliveries does the whole journal require?

**2a · Receiver bound.** For the [eight calibrated cuts](../../research/holography/common/settled/inclusion/README.md),
one unlabelled delivery cannot give the required public journal under
*any* quantum measurement. Two independent preparations of the same
classical choice suffice **if a joint projective measurement of both
deliveries is available**. The [three-delivery reader](route_prefix.py)
uses separate inverse operations and classical comparisons. The
joint measurement below is a mathematical control. No v5 construction
of that joint operation is claimed.

The target specifies the whole distribution **on each of the six
inputs**. The output is the first disclosure slot and correct letter
D, B or blank, or waiting. The receiver has no side record of the
source choice. This demand is stronger than reproducing an entropy
slope or estimating frequencies from many offers.

## What reaches the receiver

Use the [World fork 204 programs](../../research/holography/common/settled/scatter/RADII.md),
centre and plus, on DBACXZUT, with the original 54 visits and
[both complementary exposures](../../research/holography/common/settled/scatter/ECHO.md).
The inputs in each program are the two pair differences DB and AC
and the pair sum XZ, all normalized. Each triple remains orthonormal.
The [exact test](test_collective_route.py) multiplies the turns after
dropping common electric phases. The matrix of inner products, centre
bras against plus kets in that order, is
$$
 M=\frac14\begin{pmatrix}3+i&1-i&0\\1-i&3+i&0\\0&0&3-i\end{pmatrix}.
$$
For every effect $E$ the cross term between two inputs is bounded
by the geometric mean of their probabilities by Cauchy–Schwarz.
For centre D and plus B, waiting is the only possible common answer.
From the final [ticket counts](../../research/holography/common/settled/inclusion/journal.json),
the product of their waiting probabilities is
$$
 w_Cw_P=(1-13047626/2^{24})(1-11282461/2^{24})
 =.0728064\ldots < |M_{DB}|^2=1/8 .
$$
Since the effects sum to identity, their cross terms must sum to
$M_{DB}$. This proves the one-delivery obstruction.

## Exact two-delivery construction

Prepare the same chosen route and letter twice, with two separate
eight-mode registers. The cross Gram block is now the **entrywise**
square of $M$. Its diagonal is $(c,c,\bar c)$ with $c=(4+3i)/8$,
and its only other entries are $-i/8$ between D and B. Each within-route
block is still identity.

For each slot $j$ let $d_{jC},d_{jP}$ be the successive increments of
the two cumulative admission probabilities starting from zero. Allocate
one orthogonal output subspace to each (slot, letter). Its six projected
vectors have Gram matrix zero outside the two inputs with this letter.
Give those two the block
$$
 \begin{pmatrix}d_{jC}&z\eta_j\\ \bar z\eta_j&d_{jP}\end{pmatrix},
 \qquad
 \eta=(0,0,19,7,30,2,24,18)/200 ,
$$
where $z=(4+3i)/5$ for D and B and its conjugate for blank. Every
$\eta_j^2\le d_{jC}d_{jP}$ and $\sum_j\eta_j=1/2$.

Give waiting the remaining input Gram matrix. Its diagonal blocks
are $w_C I,w_P I$. The active cross block is
$(.1+.075i)I-.125iX$, where $X$ swaps D and B. Diagonalizing that
swap gives squared singular values $1/20,1/80$. Blank contributes
$1/64$. All are below $w_Cw_P$, so the waiting matrix is positive.

Factor each positive matrix into vectors in its own subspace.
Their direct sums preserve every original inner product, hence define
an isometry on the input span. The first two slots need one dimension
per letter, the next six need two, and waiting needs six. These 48
dimensions fit in $8\times8$. Extend the isometry to a unitary and
read the orthogonal output spaces, counting any unused dimensions
as waiting. The diagonals give the required probabilities exactly.

**2b · Limit.** This comparison requires storing both signals
coherently and coupling their registers. The two-preparation grant
doubles the source exposures per public block. It neither copies an
unknown input nor measures a new proper area, elapsed time or stress.
The proof uses the specific ticket calibration and says nothing about
which joint operations can be implemented on the registered tree.

From RER run

```sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_26
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_collective_route"
```
