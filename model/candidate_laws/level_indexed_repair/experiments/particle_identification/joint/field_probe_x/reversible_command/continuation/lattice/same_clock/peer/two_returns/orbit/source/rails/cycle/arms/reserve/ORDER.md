# Which early credit restores the branch order?

**2a and 2b · [Same apparatus](README.md).** Give both branches independent initial offsets. P can forecast H’s separate payments for all **64** opening pairs on both orientations and placements. For ten pairs of alternatives, the distinction P needs disappears from its later record through the end of the test. One earlier credit separates each pair.

## Two unknowns

Put 224 extra at the outside stations of A, C and D and one more outside C. Put $m,n$ extra near C and D independently, each from zero through seven. Run once to settlement for every pair. No further grants or masks enter.

P reads two unordered pairs. During the early rhythm, subtract each aggregate return from two. This counts how many of the branches missed that group. In three consecutive groups, using A’s miss as zero, the two misses give

$$
\{m\bmod 3,n\bmod 3\}.
$$

A’s first departure from its earlier three-group pattern sets the reference for the later test. Starting 16 groups later, take eight A returns as a template. Seven sums from H identify an unordered pair of rotations, as in the [short decoder](../COUNTS.md#one-new-sum). In positions modulo eight this gives

$$
\{(m+3)\bmod 8,n\}.
$$

P can compare the two pairs with all 64 possibilities. They leave **44 singletons and ten doublets**. Each doublet is of the form

$$
(i,h+3),\quad (h,i+3),\qquad 0\le i<h\le4.
$$

They reverse the two later predictions. The [reader](resolve.py) checks that these are exactly the equivalence classes of P’s **entire payment word and carried dates in groups 6–320**, including the change of rhythm. It compares the words themselves, without binning the readings.

## One adaptive question

Once P has found the two possibilities, retrieve the mark $r_j$ delivered by H at **$j=i+1$**. P reads $3j-1$ in the first case and $3j$ in the second. Thus one comparison suffices. With access only to the specified later groups, no choice of detector separates them.

To verify the formula, a near station with $m$ extra units has made $\min(3j,m+2(j-1))$ payments by the time H makes its $j$th triple. The first active visit precedes H’s first payment. Each subsequent visit has received two more units while the donors can pay fully. Its first door points to H. One in every three issues goes there, starting with the first. H has also received $j$ payments from P. Hence

$$
r_j=j+\min(j,\lfloor(m+2j)/3\rfloor)+\min(j,\lfloor(n+2j)/3\rfloor).
$$

At $j=i+1$ just the branch with $i$ falls one short. The replay verifies the formula on the first five marks of every release and consults at most one of the first four for the decision. This assumes P retains the beginning of its history and can retrieve the chosen mark.

## What the rest of the book adds

If P keeps groups 6 through settlement, the 54 classes become **57**. Seven pairs remain tied. Including the early records gives all 64. For example, $(0,4)$ and $(1,3)$ have the same intermediate reports but the very first H credit is two or three. Equal observations on a chosen interval need not remain equal under a change in what the detector can read.

After identifying the ordered pair, P predicts 64 consecutive indicators on each branch from A’s earlier pattern. H’s records check all **32,768** indicators across 256 releases. The forecasts use the prescribed destination and family of starting allocations. They do not recover an absolute time origin from a cyclic pattern alone.

[Books](both.json.gz) · [Native reproduction](both.py) · [Independent replay](resolve.py)
