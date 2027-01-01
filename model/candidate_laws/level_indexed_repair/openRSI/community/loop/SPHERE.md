# Three neighbours can rule out one common Gram matrix

**2a and 2b · Complete Level 0 · [Archived panels](../sphere/README.md) · [Replay](sphere.py)**

At clearance, workers 3, 11 and 5 each report whether their last issue went to worker 0. These three bits already rule out fitting the cold panel's mean path trace, cofactor trace and determinant with one real Gram matrix. Erasing the order of the three neighbours leaves this obstruction intact.

Use the same $N=32,768$ equally weighted clearances from the stock-four preparation and the same supplied Wilson control. The trial matches the last issue on each worker's own book. No elapsed time or extra grant enters the comparison.

## The three bits

Let $K$ be one plus the number of yes answers. This counts the tree edges at 0, including 0's own last payment. A mutual last payment would be a cycle. Write $u,w,v$ for the counts at $K=1,2,3$.

| Panel | $u$ | $w$ | $v$ | $w^2-4uv$ |
|---|---:|---:|---:|---:|
| Cold | 11,971 | 14,130 | 6,667 | −119,585,728 |
| Wilson | 8,996 | 16,425 | 7,347 | +5,406,177 |

For each starting neighbour $j$, follow last issues. If the chain reaches 0, record its last neighbour $i$ before 0. Otherwise use 0's own payee for $i$. This is the final edge on the unique undirected tree path from $j$ to 0. Put a one in row $i$ of column $j$ of $B$ and zeros elsewhere. The $K$ neighbours using their own edge are fixed, and all columns point to one of them. Thus $B^2=B$ and $\det(I+(z-1)B)=z^K$.

If a real Gram matrix $G$ reproduces the means of $\operatorname{tr}B$, $\operatorname{tr}\operatorname{cof}B$ and $\det B$, expansion in $z-1$ gives

$$
\det(I+(z-1)G)=\frac{z}{N}(u+wz+vz^2).
$$

The left side factors into real linear or constant factors by symmetry. Hence $w^2\ge 4uv$. Cold fails. Wilson passes this scalar test. For a symmetric fit to both mean matrices $B$ and $\operatorname{cof}B$, the determinant condition follows automatically. Each column of $B$ sums to one, so the fit has eigenvalue one. Setting $z=0$ then fixes the determinant from the two traces.

**How many reports would have to change?** For cold, replacing $k\le v$ trials increases the discriminant to at most $(w+k)^2-4u(v-k)$. Indeed $w$ gains at most $k$ and the product $uv$ loses at most $uk$ since $u\ge v$. Moving $k$ trials from class 3 to class 2 attains the bound. At 1,539 replacements the maximum is still $-31,591$. At 1,540 it reaches $47,632$. This is the exact threshold for the scalar test under unrestricted class replacements.

## Keeping the directions

Use neighbour order $(3,11,5)$. Compare paths starting at 11 and ending through 3 to the reverse choice of neighbours. Cold gives 6,902 against 5,840, a difference of 1,062. Wilson gives 5,789 against 5,668, a difference of 121. The corresponding differences in summed cofactor entries are 1,088 and 18. Neither empirical mean is exactly symmetric. Assigning every indirect path to 0's payee changes 415 cold trials and 1,452 Wilson trials. It leaves $K$ unchanged.

For comparison, let $A$ be the reduced incidence matrix, $D$ its three columns directed into 0, and $L=AA^T$. The uniform rooted table predicts $G=D^TL^{-1}D$ with diagonal $26/40$ and off-diagonal $7/40$. The cofactor has diagonal $627/1600$ and off-diagonal $-133/1600$. The class probabilities are $(441,798,361)/1600$, exactly on the discriminant boundary.

To see the prediction, replace $D$ by $D(I+H)$ in one copy $A'$ of $A$. Then $\det(A'A^T)/\det L=\det(I+HG)$. In the Cauchy–Binet expansion only trees survive from the unchanged copy. Each tree contributes $\det(I+HB)$ before normalization, since solving its incidence equations for the columns of $D$ gives the three unit paths restricted to the star. Comparing coefficients gives the uniform means of $B$, its cofactors and determinant.

Run `python3 -IBS sphere.py` here. The reader checks rootedness, all path columns and the exact grounded inverse using [the original reader](../sphere/reports.py). These findings concern two finite panels. They establish neither a population discrepancy nor a calibration of physical area.
