# Which descriptions preserve every comparison in this experiment?

**2a · One preparation, one copy and the [report protocol](README.md).** Fix a placement and a known gate order. Use the five sharp axes Z, L, R, M, N and the additional preparation T, either sign, or mixtures of these twelve. The [ticket weights](../device.py) are supplied. Allow the observer any comparison of the delivered records, excluding the enrollment label, ticket index and fresh draws from the source.

**Two preparations agree on these comparisons exactly when they assign the same ten probabilities to J's reading.** This is a finite description for this menu. In particular, balanced pools that agreed at every original exterior setting can now be distinguished.

## Why ten probabilities suffice

J reads the product $z$ at Z and three splits $v$ from the operators' payments. Only $v=1,2,5,6,7$ occur on the enrolled preparations. The four sign triples of product $z$ occur equally often at fixed $(v,z)$ for every preparation where it occurs. The gate order is known and its split permutation is invertible. Thus from a cell $(v,z)$ one can sample the original instruction with exactly its conditional law, the same for all preparations. The [check](check.py) reconstructs every instruction multiplicity this way. Every legal trial in this experiment then has the right conditional law. Conversely J can test membership of any cell directly.

Here are the counts of **each** sign separately among 64 tickets balanced between both poles of one output axis. On a turned gate use the inputs Z, N, M, L, R in that order. Each column sums to 32 before including the other sign.

| $v$ | Z | L | R | M | N |
|---:|---:|---:|---:|---:|---:|
| 1 | 4 | 8 | 4 | 4 | 8 |
| 2 | 4 | 4 | 8 | 4 | 8 |
| 5 | 4 | 8 | 4 | 8 | 4 |
| 6 | 4 | 4 | 8 | 8 | 4 |
| 7 | 16 | 8 | 8 | 8 | 8 |

For two equally likely columns, choose the more frequent column in the cell J reports. The sum of the cellwise maxima gives 80 correct out of 128 for Z against any other sharp axis, L against R or M against N. It gives 72 out of 128 between L or R and M or N. No other comparison can improve on these numbers because the rest of the instruction is conditionally independent of the column given the cell.

## When ten dimensions are necessary

Suppose a finite positive matrix description uses affine preparations and one ten-outcome measurement for J. Impose one further requirement. For each of the ten pairs of balanced sharp columns, **even an unrestricted binary quantum measurement gives no higher success** than J obtains. This requirement is appropriate only if such effects are meant to be accessible. The following proof extends the [six-cell argument](../../../../../../../../../../../../../openRSI/measurement/clock/SIX.md).

For detector effects $E_i$ use the isometry taking a vector $x$ into the direct sum of $\sqrt{E_i}x$. Let $P_i$ project onto summand $i$. Lift all densities by this same isometry, which preserves rank and distinguishability. Write $\Omega_a$ for the equal mixture of the two poles of axis $a$.

For $D=\Omega_a-\Omega_b$, the best binary effect projects on the positive part of $D$. The condition is therefore
$$
\sum_i |\operatorname{tr}(P_iD)|=\operatorname{tr}|D|.
$$
Each term is bounded by $\operatorname{tr}(P_i|D|)$, so equality holds term by term. When two columns tie at $i$, positivity gives $P_iD=DP_i=0$. Their **whole rows and columns** at $i$ agree.

Take two distinct cells $i,j$. At each cell exactly one sign of each sharp preparation is possible. Its sign is the predicted answer for that axis. Where the required signs disagree between the two cells, both pole densities have a zero diagonal block at one end, and hence a zero cross block by positivity. Thus $P_i\Omega_aP_j=0$ on that axis.

* If the splits agree and the products differ, every axis has this zero.
* If the splits differ, at least one axis has it. Z separates different products. At fixed product, L, R and M test the three split bits. Ties at either cell propagate this zero between axes. Each row of the table groups the five axes into two nonempty classes of equal counts. Two different rows define different bipartitions. The union of their tie edges connects all five axes, since a disconnected union would require the two partitions to coincide.

All five mixtures are therefore block diagonal across the ten cells. Each has positive weight on every cell and hence rank at least ten, also before the isometry. Ten diagonal entries carrying J's law suffice, including T and arbitrary subsequent processing. The [replay](check.py) checks the zero propagation on all 45 pairs of cells.

## A smaller fit with an observable extra prediction

Drop the unrestricted-effect requirement. One can preserve all reported frequencies **and every mixture equality** in nine dimensions. Order the cells by increasing split, plus then minus, numbered 0 through 9. For their probability vector $p$, build a weighted graph on the ten coordinates. For $i=0,\ldots,7$ put
$$
w_i=(p_i+p_{7-i})/3-[4(p_8+p_9)-1]/24.
$$
Join $i$ to $7-i$ once per unordered pair with weight $w_i$, and $i$ to $8+(i\bmod 2)$ with weight $p_i-w_i$. The replay checks nonnegativity and degrees $p$ exactly on the twelve preparations in both orders. Affinity extends this to every mixture.

Take as density the sum over edges of $w(e_i-e_j)(e_i-e_j)^*$. It is positive, trace one, affine in $p$ and supported on the nine-dimensional hyperplane perpendicular to the vector of ones. Compress the coordinate projections to that hyperplane to reproduce J's measurement. This gives an upper bound for the restricted model.

For balanced Z versus L the block of the density difference on coordinates 2 and 8 is
$$
\begin{pmatrix}0&-1/16\\-1/16&1/8\end{pmatrix}.
$$
Before compression rotate just these two coordinates to $(3e_2+e_8)/\sqrt{10}$ and $(e_2-3e_8)/\sqrt{10}$. The two probability differences become $-1/40$ and $3/20$. The resulting decision would succeed with probability **51/80**, exceeding the instruction limit of **50/80**. This is a prediction of an additional mathematical measurement. No processing of the one-copy records in this experiment can implement it. A model with the restricted effects remains consistent.

The result concerns accessible information on this apparatus. It supplies no dimension for a fundamental observer space or general rule for outcome probabilities.
