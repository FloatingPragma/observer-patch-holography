# Can the prepared disk keep a second phase?

**1 · Hinge Ratio.** The [clock on a regular disk](PATCH.md) starts all three corners alike. To start a second phase, try to keep unequal corner values without changing the square that sets the reflection. The following finite obstruction applies to the actual tree repair. It leaves open a changing square, different preparations on smaller domains and other means of telling time.

## First delivery

Take all triangles within six contacts of a centre in the regular triangular tiling. Suppose every home there has the same total square after the first delivery as at its own launch, and again after the second. Include the retained lanes.

A home has $m=0,1,2$ reversed sides. Three would give a cycle in the repair tree. The launch sends the same three corner values $q$ down each contact. Their squared lengths are $12,22,34$ respectively. The retained lanes stay in the home. Therefore the three neighbouring lengths squared must sum to three times the local one. Among these three choices only three copies of the local value work. This forces the same $m$ across the disk and its first exterior neighbours.

Two reversals per triangle require at least 64 different reversed sides on the 48 vertices of this disk. A tree cannot supply them. With none, all corners agree. That leaves one.

## Second delivery

Rotate each home to put its reversed side at slot zero. Then $q=(3,3,2)$. The settled incoming signs are $b_k$ at the three slots. Call the slot across from $k$ at the neighbour $\ell_k$. The mark is mutual, so $\ell_0=0$ and the other two labels are each 1 or 2. This gives 32 types. Count positive signs by setting bits zero through two at the corresponding slots. Bits three and four give $\ell_1-1,\ell_2-1$.

The received vectors and the sum including the two circulating lanes are

$$
p_k(i)=b_k q_{(k+\ell_k+1-i)\bmod 3},\qquad
g=(-1,1,0)+\sum_k p_k.
$$

The other retained pair cancels in the sum. The square stayed at launch, so the outgoing triple is $2g/7-p_k$. Its square changes by $4F_k/49$, where $F_k=|g|^2-7p_k\cdot g$. The [enumeration](steady.py) checks this formula against the full reflection with seven lanes.

For each type, try every triple of neighbour types with complementary signs and reciprocal slot labels. Require the three incoming changes to sum to the three outgoing changes. Within radius five this leaves 280 choices of type and triple. Delete choices that lack a reciprocal continuation at any neighbour. One deletion round leaves 92 possibilities within radius four and a second leaves 82 within radius three. Every sixfold ring touching the centre lies in that last disk.

* In types 8 through 15 the labels are $(0,2,1)$. Their neighbours have the same labels. Across either unmarked edge through the low corner that corner stays low. Thus the six triangles around it mark the six outer edges of its ring. This would give a repair cycle.
* The remaining types are 1, 2, 16, 17, 22, 23, 27 and 30. Each forces a unique triple. Cross slot $k$ and leave the next home by slot $\ell_k+1$ modulo three. On all three rings, multiplying the outgoing signs $-b_k$ for six crossings gives $-1$. Settlement requires $+1$.

This exhausts the possibilities. The only steady launch in this test has zero contrast. The [checks](test_steady.py) include the disk count and both balance tests. [Hinge Votes](../hinge_votes/README.md) changes the memory and tests this particular obstruction afresh.
