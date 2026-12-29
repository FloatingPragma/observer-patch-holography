# Which part of the combinatorial hierarchy does Janus implement?

[Journal](../JOURNAL.md) · [Causal reader](README.md) · [Operator counts](../records/hierarchy/operators.json) · [Recodings](../records/hierarchy/encodings.json)

## From a reported pair to three operations

The historical construction starts with a distinguished list of independent
binary strings. Each nonempty subset of the list spans a space under XOR.
Remove zero to get a closed set of labels. Two generators $a,b$ give
$\{a\},\{b\},\{a,b,a\oplus b\}$. Counting every subspace instead
would include $\{a\oplus b\}$ and change the answer.

To use the three sets as independent generators at the next step, choose
an invertible binary matrix for each set whose nonzero fixed vectors
are exactly the members of the set. Read the matrix entries as a string.
The strings must be linearly independent over the two-element field.
[SLAC-PUB-3566, §3.2](https://www.slac.stanford.edu/pubs/slacpubs/3500/slac-pub-3566.pdf#page=16)
gives the fixed-vector requirement.
[Noyes, *Discrete Gravity*, pp. 4–5](https://www.slac.stanford.edu/pubs/slacpubs/5000/slac-pub-5218.pdf#page=4)
distinguishes this construction from growing a string universe by
adding a random column on a null comparison. Janus uses its own local
clock and delivery rule.

**2a · Exact first step.** Write $X,Y$ for the two negative indicators.
The verdict is $W=X\oplus Y$. Any receiver of the page can read

| Fixed space | Output on $(X,Y)$ | Matrix |
| --- | --- | --- |
| First axis | $(W,Y)$ | $U=\left(\begin{smallmatrix}1&1\\0&1\end{smallmatrix}\right)$ |
| Second axis | $(X,W)$ | $L=\left(\begin{smallmatrix}1&0\\1&1\end{smallmatrix}\right)$ |
| Whole plane | $(X,Y)$ | $I$ |

Each map is the unique invertible map with that fixed space. For
example, fixing the first axis leaves only two possible images of the
second unit vector. One gives the identity. The other gives $U$.
The three matrices are independent because their two off-diagonal
entries separately select $U$ and $L$, leaving $I$. The three
individual bits $X,Y,W$ obey one relation. Their rank is at most two.
The promotion concerns maps that can be read from a page.

## What has to cross the next comparison?

**1 · Conditional memory bound.** Use the entries of $U,L,I$ in row
order as four-bit inputs in two successive pairs. Consider only
invertible binary linear transformations that return the first pair
before the second arrives. They have the form

$$
(u,v)\longmapsto(Au,Cu+Bv).
$$

A single bit from the first pair implies $\operatorname{rank} C\le1$.
If the bit is its verdict, both columns of $C$ must be equal. This
is an algebraic test of a proposed realization. The actual Janus
service does not take flattened matrices as its input.

One target fixed space is $\mathrm{span}(U,L)$. The first rows of
$U,L$ form a basis, as do their last rows. Thus the space is the
graph $v=Fu$ of an invertible $F$. Fixing precisely that graph
requires $A=I$, $C=(I+B)F$, and no nonzero fixed vector of $B$.
Otherwise a vector $(0,v)$ outside the graph would be fixed.
Hence $C$ has rank two. One carried bit cannot suffice in row order.

[Enumeration](operators.py) permits both bits and finds an independent
family for the seven targets. For a fixed carried verdict all 24
permutations of the four entries fail. In 20 permutations at least one
target has no operator. In the remaining four, the six targets indexed
by $U,L,UL,UI,LI,ULI$ together have only five dimensions available.
Here juxtaposition names the span of a subset, never a matrix product.

**Control.** An invertible change of the four coordinates can mix
entries. Any independent triple in four bits is possible, since one
can extend both triples to bases. [Exact backtracking](encodings.py)
tests $15\cdot14\cdot12=2520$ ordered triples. It visits every unordered
triple once and restores the six permutations. For each triple it
asks whether one can pick a matrix per target outside the span of
earlier picks, trying all choices until a witness exists.

| Permitted dependence of the second pair | Every target possible separately | Seven independent maps possible |
| --- | ---: | ---: |
| Both bits | 2,520 | 2,520 |
| One linear bit chosen per map | 1,440 | 1,440 |
| Only the verdict | 642 | 570 |

For example, send the three vectors to $(1,3,4)$ in integer notation
with the first coordinate in the lowest bit. The [seven witness
matrices](../records/hierarchy/operators.json) then pass with a single
verdict. This extra encoding has to be justified by the observer's
operations. There is no general exclusion for one-bit memory.

## How much is left free?

In four dimensions there are 7, 74 and 776 invertible maps for a
specified fixed space of dimension 3, 2 and 1 respectively. Enumerate
all matrices with nonzero columns and reject dependent columns.
Process the seven targets in decreasing order of dimension. After $i$
independent choices their span contains $2^i$ matrices. Zero and the
$i$ chosen matrices cannot have the required next properties.
Subtracting at most $2^i-i-1$ choices at each stage leaves at least
1,091,948,733,225,000 labelled families without a memory restriction.

The next abstract step is feasible too. For any prescribed span
$S\subset\mathbb F_2^{16}$ of $k$ generators, $1\le k\le7$,
choose a complement of dimension $m=16-k$. Take maps
$(s,t)\mapsto(s+At,Bt)$ where $B$ and $B-I$ are invertible.
Their fixed space is exactly $S$. Differences of allowed maps span
all entries of $A$. They also span the lower right block.

* For any off-diagonal entry take a block diagonal $B$ with the two
  indices in different blocks of sizes 2 and $m-2$. Use companion
  matrices for $x^d+x+1$ in each block of size $d$. Neither 0 nor 1
  is a root. Flipping that off-diagonal entry keeps both required
  matrices block triangular with the same invertible diagonal blocks.
* The companions for $x^m+x+1$ and $x^m+x^{m-1}+1$ differ in one
  off-diagonal entry and one diagonal entry. Subtract the former
  difference and permute coordinates to get each diagonal unit.

Including one allowed map with its identity block gives at least
$16m+1\ge145$ independent directions in the span of candidates for
each target. Fewer than 127 previous picks cannot exhaust it. Hence
one can choose 127 independent maps, even though the comparison
does not specify a unique choice.

This construction squares the string length at every promotion,
giving lengths $2,4,16,256$. It cannot promote $2^{127}-1$ targets
to independent matrices of size $256\times256$. That is the source
of the historical stop. Observers testing membership on finite
journals face a different bound, the number of distinct records.
