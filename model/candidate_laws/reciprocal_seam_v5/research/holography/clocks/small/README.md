# A single held comparison decides three or four directions

**2b · Observer perspective and consensus.** On complete spheres of the reciprocal seam law, three independent real coordinates with any common norm
predict an exact delay between two named observers. The held comparison
rejects three coordinates at **3,852 of 3,915 eligible centres**.
Every rejection admits four maximum coordinates. Every other selected
comparison admits three. These are dimensions of first-delivery tables
in normed spaces. The readings measure dependency depths. Proper durations,
optical reciprocity and the identification of any direction as time
require the [separate clock tests](../audit/README.md).

## The observation

At Level 4 the fixed central receiver C is 0. Its unit neighbours in
recorded port order are 1024, 3 and 256. B is 4053, at 56 from C
and 55 from each neighbour.

| Origin | C | 1024 | 3 | 256 | B |
|---|---:|---:|---:|---:|---:|
| 12 | 3 | 4 | 2 | 4 | 55 |
| 3331 | 94 | 93 | 95 | 93 | 47 |

The table and five receiver exchanges admit three coordinates. Every such
realization predicts that 3331 first receives 12 on version **97**. The
record is **95**, confirmed in reverse. For a control on the same sphere,
C = 9 with neighbours 14, 11, 262 and B = 3 has the selected pair
2 and 3331. Both the prediction and the direct record are 94.
[Receipts and further controls](results.json)

## Exact test for seven sites

Let \(C=0\), let \(A_i,A_j,A_k\) have norm 1 and mutual distances 2,
and let B have norm \(D\) and distance \(D-1\) from all three.
Use first-delivery versions as exact pair distances. Suppose the two
reports have the following ranges, with \(r\ge1,\ t\ge2\).

| Report | C | Ai | Aj | Ak | B |
|---|---:|---:|---:|---:|---:|
| X | \(r\) | \(r-1\) | \(r+1\) | \(r+1\) | \(u\) |
| Y | \(t\) | \(t+1\) | \(t-1\) | \(t-1\) | \(v\) |

**Claim.** For metric readings the least dimension among real normed
spaces is three if the direct distance \(\ell=d(X,Y)\) equals \(r+t\)
and four if it is shorter. With the direct comparison withheld, replace
\(\ell\) by \(\min(r+t,u+v)\).

**Necessity.** Take a norm-one functional \(f\) attaining the norm of B.
It gives 1 on each A. Three pairwise equidistant distinct points cannot
lie on a line, so the A vectors are independent. In three dimensions
they form a basis. A norm-one functional \(g\) attaining the norm of
\(Y-A_i\) gives \(g(Y)=t\) and has basis values \((-1,1,1)\) by
the three Y comparisons. Norming \(X-A_j\) gives a functional with
values \((1,-1,s)\), \(s\ge-1\), and value \(r\) on X.
Norming \(X-A_k\) gives \((1,s',-1)\) with the same value on X.
If \(-g(X)<r\), subtracting \(-g\) from these two functionals gives
\((1+s)x_k>0,\ (1+s')x_j>0\). Both coefficients of X in slots
\(j,k\) are positive. But then \(f(X)>r\), a contradiction.
Thus \(g(Y-X)=t+r\), proving the prediction.

**Sufficiency.** Give C four zeros. The three A vectors have all entries
1 except a single \(-1\) in the second, third and fourth slots respectively.
Use the maximum absolute coordinate difference and set
\[
 B=(D,t-v,D-2,D-2),\quad X=(D-u,t-\ell,r,r),\quad
 Y=(D-v,t,t-2,t-2).
\]
The triangle bounds give \(2-D\le t-v\le D-2\),
\(|r-t|+2\le\ell\le r+t\), \(|u-v|\le\ell\le u+v\).
The other bounds follow from triangles with C and the A vectors.
The first slot realizes the X and Y ranges to B. The second realizes
their mutual range. All 21 distances are checked directly for each
table. At \(\ell=r+t\) the second slot of X is \(-r\).
Deleting the fourth slot preserves all distances. When the direct
reading is absent its largest allowed value is \(\min(r+t,u+v)\),
which also satisfies every lower bound.

**Level 202.** The [independence proof](../../receivers/FourReadings.lean)
uses the same supporting functionals with fixed readings. Its
two-report contradiction uses \(2(r-u)+(t-v)>D\).
The criterion above needs only \(r+t>u+v\). In the
[Level 202 table](../../receivers/axis.json), X = 1426063360 and
Y = 1378093056 would require 21,032 in three dimensions. The two
comparisons with B bound the value by 17,632. No direct X to Y
reading is assumed. The [seven-receiver check](../audit/README.md)
retains both additional far receivers as well.

## Complete small spheres

The [selection](selection.md) uses all centres with three unit neighbours
and every B reaching the three neighbours one version before C. Choose
the first port with complementary classes X and Y, then the most distant
member of each class at C, breaking ties by label. The selection uses
neither the direct X to Y reading nor their arrivals at B.
A centre can admit multiple B choices. These repeat the direct comparison.

| Level | Centres | Direct shorter | Direct equal | Panels | Four forced via B | Extra rejections by direct comparison |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 39 | 34 | 5 | 52 | 35 | 6 |
| 2 | 118 | 110 | 8 | 427 | 310 | 79 |
| 3 | 670 | 661 | 9 | 8,284 | 6,449 | 1,468 |
| 4 | 3,088 | 3,047 | 41 | 156,160 | 107,346 | 40,310 |

Seven centres, covering 17 panels, have X equal to a unit neighbour.
All seven give equality automatically. Restricting to distinct names
leaves 3,852 shorter and 56 equal out of 3,908 centres. Of 50,783
panels admitting three coordinates before the direct comparison,
41,863 lose that possibility on reading it. The fixed least-centre,
farthest-B tests on Levels 1 to 4 predict 19, 22, 48 and 97.
The direct readings are 4, 22, 42 and 95.

## All origins relative to the five anchors

This is a separate test. Require **every** origin's distances to the
five anchors jointly. Omit all distances between nonanchors, including
X to Y. Different origins may share coordinates. The 164,923 panels
supply 809,172,551 origin rows with multiplicity.

| Level | Four forced by any complementary pair | Four with extra bounds | Three certified | Three or four |
|---:|---:|---:|---:|---:|
| 1 | 43 | 51 | 0 | 1 |
| 2 | 412 | 427 | 0 | 0 |
| 3 | 8,267 | 8,283 | 1 | 0 |
| 4 | 155,536 | 155,848 | 193 | 119 |

Every eligible centre has some B requiring four. The [reader](panels.py)
keeps all 120 unresolved panels and the 194 three-dimensional certificates.
Its counts use these bounds.

**Four suffice.** Fix B at \((D,D-2,D-2,D-2)\) with C and A as above.
Write an origin's ranges as \(r,r_i,b\) at C, the three A and B.
For \(r>0\) the data give \(\min_i r_i=r-1,\ \max_i r_i\le r+1\).
If any \(r_i=r+1\), use \((D-b,r_0-1,r_1-1,r_2-1)\).
Otherwise take first slot \(r\), keep the three other slots and replace
one with \(D-2-b\) at a minimizing index. This realizes B's distance
and leaves that A's equality in the first slot. For the two other A
bounds the replacement needs \(r+D-b\ge3\) with one minimizer or
at least 4 with multiple minimizers. All rows pass these inequalities
and the anchor triangle bounds. C itself takes zero.

**Extra lower bounds.** Under the dimension-three hypothesis write
\(B=\sum\beta_i A_i\), so \(\sum\beta_i=D\).
Two nonpositive coefficients are impossible. For such \(i,k\), norm
\(A_i-A_j\) with \(j\) the remaining index. The value on B is
at most \(2\beta_i-D\) but at least \(2-D\).
With one negative coefficient at \(i\), the same comparison against
each other \(j\) gives \(\beta_j\le D-1\).

Set \(w_j=1+r_j-r\), \(L=D-r+b\). For each positive coefficient
at \(j\) with \(w_j>0\), a necessary inequality is
\[
 w_j\beta_j+\sum_{\beta_i<0} w_i\beta_i\le L .
\]
Indeed norm the report minus \(A_j\) by \(p\), writing its value on
the report as \(r-s\). Then \(0\le s\le2-w_j\),
\(p(A_j)=1-w_j-s,\ p(A_i)\ge1-w_i-s\), and
\(p(B)\ge r-s-b\). The only possible relaxation on the right is
\(s(1-\beta_j-\sum_{\beta_i<0}\beta_i)\).
This is nonpositive with one negative coefficient. With all coefficients
nonnegative the only case needing care is \(w_j=1,\ \beta_j<1\).
Then \(L\ge1\) by the triangle with \(A_j\), proving the bound directly.
A zero coefficient also satisfies its cap in the nonnegative case.

The reader compares the sum of the three individual caps with D.
For a single negative coefficient \(-z\), the other two must sum to
\(D+z\). Each pair of upper bounds gives a linear inequality in
\(z\ge0\). Their common interval is checked exactly. The
[tests](test_panels.py) independently intersect those inequalities
with rational arithmetic on Levels 1 and 2 and the fixed centres on
Levels 3 and 4.

**Three suffice on 194 panels.** Use the sum of absolute differences
with \(A_i=e_i\). The recorded certificate lists twice the three
positive coordinates of B. For every report assign twice its coordinates
initially as \(1+r-r_i\). Increase the coordinates with \(r_i=r-1\)
up to B's entries until the sum of positive overlaps is \(r+D-b\)
in doubled units. Put any excess radius into a negative coordinate
with \(r_i=r+1\), or add it beyond an attained B entry. The reader
verifies all five distances on every row of each returned certificate.
For example Level 4 at C = 226 with neighbours 145, 227, 238 and
B = 80 admits \(B=(2,23,2)\). A failed construction alone excludes
no dimension.

## Evidence and replay

[Release](../../../../cloud/receipts/campaign.json) 20261216-recorded-seam-v5,
job 20261216-v5-r13952-02, seed 2026120113, shot 0. Campaign SHA-256
~~~text
444802462d61062fa3ce4969997db5b008208a4d37e0c8d08a8825509cea250b
~~~
The [receipt](results.json) records each verified manifest and archive
digest. The reader uses the complete first-receipt tables with missing
entries omitted, checks the reversed versions and load agreement, and
replays the held readings on the same preparations. It supplies no
elapsed clock calibration, light speed or curvature. Run from this
directory with the mounted archives and the repository Python environment.

~~~sh
python -B panels.py
python -B -m pytest -q -p no:cacheprovider test_panels.py
~~~
