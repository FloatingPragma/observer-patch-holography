# What extra prediction comes with the smallest fit to J’s ten reports?

**2a and 2b · one preparation, one copy.** On the [ten-outcome apparatus](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/letters/TEN.md) the least Hilbert dimension that fits J’s answers and identifies indistinguishable mixtures is **nine**. Allowing every binary measurement in that smallest description would make the following prediction.

Give equal prior weight to balanced Z and one other balanced sharp axis. For *each* of L, R, M and N, the best unrestricted quantum decision would succeed with probability at least
$$
 \frac12+\frac{1+\sqrt{21}}{32}=0.67445\ldots .
$$
One nine-dimensional fit attains this bound on all four comparisons at once. Even the full written instruction gives only $5/8=0.625$. Thus these effects would be additional instruments. They cannot be implemented by processing any of the one-copy reports. With effects restricted to the recorded comparisons, dimension nine remains consistent. [Ten dimensions suffice](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/letters/TEN.md#when-ten-dimensions-are-necessary) if all the binary decisions must preserve the observed limits.

## What is being fitted?

In the [funded protocol](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/letters/README.md) J is 1028 on the complete Level 4 or 32674306 on either bounded Level 202 placement. The three V operators compare their own first two receipts. J reads $z$ on receipts 1–3 and the split number $v$ from the incoming doors on receipts 4–8. Gates, funding, preparation weights and the timetable of allowed reports are supplied. Keep the placement and gate order fixed. The [replay](compression.py) reads these reports and matches the eight products on separately prepared copies. For all twelve preparations it also checks that sampling one instruction conditionally on $(v,z)$ reconstructs its complete distribution, using the same rule regardless of preparation. Consequently every mixture equality on J’s ten cells is an equality for all the one-copy comparisons of this menu. Enrollment labels and ticket indices are excluded.

Use finite positive trace-one matrices, affine mixing and a single ten-outcome measurement for J. Require equal matrices whenever the mixtures have identical reported distributions. As in the [six-cell proof](SIX.md#which-equalities-must-a-fit-respect), lift this measurement to orthogonal cell projections by the isometry with components $\sqrt{E_i}$. All ranks and trace distances of lifted matrices are unchanged.

Order cells by $v=1,2,5,6,7$ with plus then minus within each split, numbered 0 through 9. Write $R$ for **16 times** each preparation matrix. The ten sharp poles give these diagonal traces in both gate orders, using the [input permutation](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/letters/TEN.md#why-ten-probabilities-suffice) for turned gates. Reverse the sign within every split for the opposite pole.

| Positive pole | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Z | 2 | 0 | 2 | 0 | 2 | 0 | 2 | 0 | 8 | 0 |
| L | 0 | 4 | 2 | 0 | 0 | 4 | 2 | 0 | 0 | 4 |
| R | 2 | 0 | 0 | 4 | 2 | 0 | 0 | 4 | 0 | 4 |
| M | 2 | 0 | 2 | 0 | 0 | 4 | 0 | 4 | 0 | 4 |
| N | 0 | 4 | 0 | 4 | 2 | 0 | 2 | 0 | 0 | 4 |
| T straight | 2 | 0 | 5 | 0 | 0 | 4 | 0 | 1 | 3 | 1 |
| T turned | 5 | 0 | 0 | 1 | 2 | 0 | 0 | 4 | 3 | 1 |

## Three equalities constrain every sharp pole

For this paragraph write the pole names for their scaled matrices. The sharp rows have rank seven. Their dependencies, with $\delta_A=A_+-A_-$, are
$$
 \delta_Z+\delta_L+\delta_R=0,\qquad
 L_+ + R_+ = M_+ + N_+,\qquad L_- + R_- = M_- + N_- .
$$
A zero diagonal trace kills that entire row and column of a positive matrix. For any pair of different cells retain in these three equations only the poles positive at **both**. The remaining block entries must all vanish except on the following pairs, where the entry is common to every retained pole.

* Each $i<8$ can meet its hub $h(i)=8+(i\bmod 2)$.
* Each $i<8$ can meet its partner $j=7-i$.

For example, on $(0,8)$ only $Z_+,L_-,N_-$ remain and the equations set all three entries equal. On $(0,2)$ only $Z_+,M_+,N_-$ remain and each is zero. The replay checks the rank of the three equations on every one of the 45 pairs. This argument concerns sharp poles only.

## Why one dimension is the most that can be saved

Within each cell keep the support of the diagonal block of the sum of the **ten sharp matrices**. Discarded directions have zero rows in every sharp matrix. In each retained cell choose a unit vector giving positive diagonal entries for every sharp pole present there. This just avoids finitely many proper kernels. Compress the ten matrices to these ten vectors. Every kernel vector $\lambda$ of the compressed sum is killed by each compressed matrix.

If either hub coefficient vanishes, its Z pole kills all four peripheral coefficients of the same parity. For every remaining peripheral cell $i$, some sharp pole sees $i$ and its partner but misses $h(i)$. Its row at $i$ involves just $i$ and that partner. This kills the four other peripheral coefficients. The last hub must then vanish too. Thus specifying one hub coefficient determines a kernel vector. The sum has rank at least nine.

In a nine-dimensional fit, each retained cell must have dimension one. Otherwise add a second orthogonal vector in such a cell. The compression on eleven vectors has kernel dimension at least two.

* For an enlarged hub choose a nonzero kernel vector with the opposite hub coefficient zero. The preceding propagation leaves only the enlarged cell, impossible since its retained diagonal sum is positive definite.
* For an enlarged peripheral cell $i$ choose a nonzero kernel vector with its own hub coefficient zero. Z and then the partner equations kill all peripheral coefficients except $i$ and $7-i$. One L or R pole sees the opposite hub and misses both these cells. Its hub row kills the last hub coefficient. Its Z counterpart then kills $7-i$. Again a single retained cell cannot support the vector.

This proves the lower bound and fixes the sizes of the sharp blocks without any condition on T.

## The extra decision forced in dimension nine

Rephase the ten cell vectors so the common kernel vector is nonnegative. Denote its entries by $\lambda_i$. For a partner pair $i,j$, use a pole with diagonal 2 at $i$ missing $h(i)$, and then one with diagonal 2 at $j$ missing $h(j)$. Writing $x$ for their common entry in position $(i,j)$ gives
$$
 2\lambda_i+x\lambda_j=0,\qquad
 2\lambda_j+\bar x\lambda_i=0 .
$$
Either both coefficients vanish or they are equal and $x=-2$. Write $y_i$ for the entry between $i$ and its hub. The Z rows give
$$
 y_i=-2\lambda_i/\lambda_{h(i)},\qquad
 \sum_{i:h(i)=h}\lambda_i^2=4\lambda_h^2 .
$$
Every partner pair meets opposite hubs, so both hubs have equal coefficients. Normalize these to one and write $t_i=\lambda_i^2$.

Fix any sharp axis $A$ other than Z. Its two poles each see one hub with diagonal 4, two neighbours $i,k$ of that hub with diagonal 4, and their partners with diagonal 2. The hub equation gives $t_i+t_k=2$. Thus the two remaining neighbours of that hub also have squared coefficients summing to two.

Let $\Omega_A$ denote the balanced density of the two poles. In $32(\Omega_Z-\Omega_A)$ each hub has diagonal 4. Its links to the two cells of A weight 4 cancel. Its other two neighbours have diagonal zero, links $-2\sqrt{t_i}$ to this hub and links $+2$ to their own partners of diagonal $-2$ whenever $t_i>0$. No other links remain except possible partner entries when $t_i=0$. The two hubs therefore give disjoint five-coordinate blocks.

In each block take the normalized combination of the two zero-diagonal neighbours with coefficients $\sqrt{t_i/2}$, and the same combination of their partners. Together with the hub these span an invariant triple with matrix
$$
 \begin{pmatrix}4&-2\sqrt2&0\\-2\sqrt2&0&2\\0&2&-2\end{pmatrix}
$$
and eigenvalues $0,1\pm\sqrt{21}$. A vanishing coefficient simply drops its pair from these combinations. Each remaining two-dimensional block has diagonal $0,-2$ and contributes a nonnegative amount to the positive part. If all $\lambda_i>0$ its off-diagonal is 2, contributing $\sqrt5-1$.

For equal priors the success probability is one half plus half the trace of the positive part of the density difference, by projecting on its positive eigenspace. Undo the factor of 32. The two triples force the bound stated above. If no coefficient vanishes, the optimum is exactly $1/2+(\sqrt{21}+\sqrt5)/32$. The [earlier nine-dimensional construction](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/letters/TEN.md#a-smaller-fit-with-an-observable-extra-prediction) has this property.

## A fit attaining the lower prediction, including T

Use active peripheral cells $\{0,1,6,7\}$ in straight order and $\{2,3,4,5\}$ in turned order. Begin with the table diagonals. For every sharp pole put $-2\sqrt2$ between each active cell and its hub when both occur, and $-2$ on each active partner pair when both occur. Complete all entries by symmetry and set unspecified entries to zero. This makes every inactive partner link zero.

For T+ let $i=0$ straight or $4$ turned. For T− add one to $i$. The only nonzero entries off the diagonal are
$$
 R_{i,h(i)}=-\sqrt2,\qquad R_{i,7-i}=-1,\qquad R_{8,9}=-1
$$
and their transposes.

Multiply the active rows and columns by $\sqrt2$. Each resulting matrix has nonpositive entries off the diagonal, zero row sums on the active cells and hubs, and only nonnegative isolated diagonals elsewhere. It is positive by summing weighted squared differences. Undoing this invertible congruence gives a common kernel vector equal to $\sqrt2$ on active cells, one on both hubs and zero elsewhere. Divide the original matrices by 16 and compress the coordinate measurement to the vector’s orthogonal complement.

The fourth independent relation from T is $\delta_T=\delta_Z+\delta_L/2+\delta_M$ straight and $\delta_T=-\delta_L+\delta_M/2$ turned. The explicit matrices obey these and the three sharp relations. The replay checks that the reported rows and the flattened matrices both have rank eight. Since taking diagonals recovers the rows, all mixture equalities hold. In every comparison above, only the two triples contribute positive eigenvalues. This proves simultaneous attainment.

Run `python3 -IBS compression.py` here. The replay checks the three archived placements, both gate orders, all twelve instruction laws and the construction in exact arithmetic after the diagonal rescaling. This is a result for exact counts. It gives no finite-noise dimension threshold, sampling mechanism or physical implementation of the additional effects.
