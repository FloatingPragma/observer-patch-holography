# Can cancellation replace the numerical pole weights?

**Janus v1, alternative implementation of one sampler.** Start with one token for each of the twelve recovered signs. On each proposed comparison, let agreements and disagreements cancel in pairs. Use the remaining counts as the next bag. A fair bit stream and successive bags give the ordinary Janus draw. Neither an angle nor an irrational weight enters the [sampler](cancel.py).

This is a design choice for making the comparisons in [the experiment](README.md). The reference law still supplies its question register, initial preparation, indexed randomness, transport and journals. The final law remains open.

## 1 · An integer operation

Choose one member of each opposite pair and write $H$ for the six-by-six table of signs. Entries are positive for zero or two differing bits and negative otherwise. Put $S=H-I$. The [recovered table](forecast.json) gives $S^2=5I$ and $H^2=2H+4I$. Reversing representatives conjugates both matrices by diagonal signs.

For a fixed request $j$, let each token $k$ vote $H_{ik}H_{jk}$ about each candidate $i$. Make as many new tokens of type $i$ as the absolute excess of either sign. Reversing $k$ leaves a vote unchanged. The two orientations of $i$ get equal counts. Work with one copy per axis, removing the common factor two after each update.

If $j$ has $a$ tokens and each other axis has $b$, the next counts are

$$
a'=a+5b,\qquad b'=a+b.
$$

Indeed $(H^2)_{ij}=2H_{ij}$ off the diagonal, and changing the count of $j$ contributes $(a-b)H_{ij}$. Equal starting counts therefore give $(1,1),(6,2),(16,8),(56,24),\ldots$. The ratio $a/b$ iterates $x\mapsto(x+5)/(x+1)$. The positive fixed point is $\sqrt5$. Consecutive ratios bracket it because this map is decreasing and the first pair is 1 and 3. They converge since the second iterate $(3x+5)/(x+3)$ has derivative $4/(x+3)^2$ for $x\ge1$.

Thus one oriented pole gets probability $\sqrt5/[2(\sqrt5+5)]$ if aligned and $1/[2(\sqrt5+5)]$ otherwise, exactly the Janus weights. The corresponding off-axis comparison is $H_{ij}/\sqrt5$. Equal weights without the updates give $H_{ij}/3$.

Every cumulative bin boundary in a fixed ordering is a fractional linear function of that ratio with positive denominator. Its value lies between the two successive boundaries even when the function decreases. Read another fair bit and refine the two bags. Return a pole only if the whole dyadic draw interval lies in its bin for both bags. The same choice then holds in the limit. The intervals shrink and the draw avoids the finite set of limiting boundaries with probability one. This proves almost sure termination for the sampling step. It promises no uniform bound on the number of bits.

## 2a · Does reciprocity determine the result?

There is a stronger statement for this update. Allow arbitrary nonnegative axis weights for each request. Require normalized fixed points of the cancellation rule and the same **mean comparison** when the two questions are interchanged. Then the axis weights and the resulting mean table are unique. No equality among off-axis weights is assumed.

Fix a column $j$. Let $p$ be its probability vector, $D$ the diagonal of row $j$ of $H$, $M=DHD$ and $R_j=HDp$ the six observable means in this column. The fixed point condition is

$$
|Mp|=\lambda p,\qquad \lambda=\sum_i|(Mp)_i| .
$$

Row $j$ of $M$ is all ones, so $\lambda>0$. Write $p=p_++p_-$ according to the signs of $Mp$. A zero entry of $Mp$ has zero weight. Then $Mp=\lambda(p_+-p_-)$ and $M^2=2M+4I$ imply

$$
p_-^\top M p_-=(1-\lambda/2-2/\lambda)\,\|p_-\|^2.
$$

To see this, apply $M$ to $2p_-=p-Mp/\lambda$ and take the product with $p_-$. The coefficient is strictly negative. But $p_-$ vanishes at $j$, and on the remaining five vertices the negative edges of $M$ form a pentagon. Indeed $(M^2)_{ij}=2$ for $i\ne j$ counts the signed row sum, giving two negative neighbours at every such vertex. For any nonnegative $v$ supported there,

$$
v^\top Mv=(\sum_i v_i)^2-4\sum_{ik\ \mathrm{negative},\ i<k} v_i v_k\ \ge 0 .
$$

For the inequality, move all weight on any two nonadjacent positive vertices to the one with larger neighbour sum. The edge sum cannot decrease. Repeat until the support is a clique, hence at most one edge. Its product is at most one quarter of the squared total. This forces $p_-=0$.

It follows that $Mp=\lambda p$ and $\lambda=1+\sqrt5$. All columns of $R$ lie in the range of $Q=(I+S/\sqrt5)/2$, a rank-three orthogonal projector. Reciprocity gives $R=QRQ$. Its diagonal is one. The six symmetric outer products of $Qe_i$ span the symmetric forms on this three-dimensional range. Their Gram matrix has entries $Q_{ij}^2$, hence is $I/5+J/20$ with $J$ all ones and is nonsingular. The diagonal therefore determines the symmetric form. Since $2Q$ fits, $R=2Q$. Recover $p$ by taking the absolute column and dividing by $1+\sqrt5$.

Without reciprocity one column can be perturbed in the range of $Q$ while keeping its diagonal entry fixed. A sufficiently small perturbation preserves every sign and hence the fixed point after normalization. The calculation does not determine the split between opposite poles from products alone. Equal initial counts make it fair in the implementation.

## What this settles

The [checks](test_cancel.py) compare the table with the native signs, test both sides of each cumulative threshold and compare complete settlements. The [full replay](verify.py) uses the local cell and the original question tapes. It checks all held-back books against the independently generated Collider digests. This is a calculation on the law. Private random bits never enter the blind reader.

A home can start the sampler before any replies. Take its own [A1 faces](../../../../Lean/ObserverPatchHolography/CoreAxioms.lean) in the [executable naming convention](../../../archived_laws/fold/frames.py). For a port pair the four cases are equality, a shared edge, a common neighbour without an edge, and the remaining opposite. Only the first two have positive sign. The [check](verify.py) reconstructs this table from the local face list alone before settling any book and compares it with the independently frozen prediction. Thus no first release has to read its own future. The two tables play different roles. The installed local cell supplies the wiring. The retrospective reader discovers the same relations in the comparisons after calibration. No observation here forces the choice of cancellation, identifies an absolute physical bearing, calibrates a proper clock or weighs an excitation.
