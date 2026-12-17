# An offset changes the six-holder area test

The [three-pair comparison](q_union.md) excludes a positive minimum cut for
the **absolute** mean log multiplicity \(Z\). Its **changes** admit one common
positive cut construction on all 64 regions. The distinction matters whenever
the zero of area is supplied separately for each region.

## 2a · Two connected comparisons

Use the same stop after the first visit on \(AJ,DL,BC\). One bank counts
lowers. On fresh copies another measures routed exchange signs. Each matched
pair has one lower and one identical positive. For ends of *different* pairs
the sign mean equals the probability of equal labels, since exchanging unlike
labels takes the word outside this support. Write \(p=\Pr(A=D)\), with both
labels fair and the third pair independent. Set \(L=\ln 2\).

For a region \(R\), let \(m\) count split pairs and \(n\) count lowers on their
inside ends. Fully included pairs add a fixed offset to the count. Define
\(Z_R=\mathbb E\ln\binom mn\), \(H_R=H(n)\) and
\(D_f(R,S)=f_R+f_S-f_{R\cap S}-f_{R\cup S}\).
All four sets in each comparison are intervals on J–A–B–C–D–L.

* \(D_Z(ABC,BCD)=-(1-p)L\). Only the union contributes. Even the fair
  reference fails by \(L/2\).
* \(D_{H+Z}(AJ,ABCD)=-p\ln(2p)-(1-p)\ln(2(1-p))\). The intersection A
  and union JABCD each give \(L\), AJ gives zero, and ABCD has two split
  ends. At \(p=1/4,3/4\) the deficit is \(0.130812\) nats. At the uniform
  reference \(H+Z=mL\) on every region, the cut of the three matched links.

[A positive minimum cut requires nonnegative contrasts](overlap_cuts.md).
Adding a constant or an additive holder volume cancels from both tests.

## 2b · A common network once regional offsets are allowed

Let \(V\) be the six holders, \(M\) the three matched pairs and \(O\) the
other twelve unordered pairs. For \(S\subseteq V\), give a separate free
centre unit spokes to the terminals in \(S\). Its minimum cut for \(R\) is
\(T_S=\min(|R\cap S|,|S\setminus R|)\). Write \(\bar e=V\setminus e\),
\(c=\ln(4/3)\) and \(s_e=\Pr(\text{equal labels on }e)\). Supply the fixed
offset
\[
 K_R=\frac L2\sum_{e\in O}T_e+\frac c2 T_V .
\]
Then the following nonnegative spoke weights work simultaneously on every region.
\[
 K_R+Z_R=\frac{\ln3}{4}\sum_{e\in M} T_{\bar e}
  +\sum_{e\in O}\left[\frac L2 s_e T_e+
                       \frac c4(1-s_e)T_{\bar e}\right].
\]
The centres choose sides independently by majority, regardless of spoke
weight. Thus the same topology works with **averaged** weights even when
the word is unknown. No interchange of arbitrary minima and expectations
is required.

### Why these coefficients

For one sharp word let \(U\subset O\) be its six unlike pairs. Put
\(a=\sum_M T_{\bar e},\ b=\sum_U T_{\bar e},\ o=\sum_U T_e,\ t=T_V\).
Seek \(4\ln\binom mn=\alpha a+\beta b-\gamma o-\delta t\).
Use complements to take \(k=|R|\le3\). For \(k\le2\), \(a=2k,b=4k\)
by the degrees one and two of \(M,U\). A singleton has \(o=2\) and two
unlike split ends also have \(o=2\). Hence \(2\alpha+4\beta-\delta=2\gamma\)
and \(\gamma=2L\). For \(k=3\), \(a=3+m,\ b=6+o\). The cases
\((m,o)=(1,4),(3,6),(3,2)\) have multiplicities \(1,1,3\).
They force \(\alpha=\gamma-\beta=\ln3\), hence \(\beta=c,\delta=2c\).
This fixes \(c\) within this ansatz. Moving the two negative terms to the
left and completing the sum over \(O\) gives the displayed network.

[The checks](test_q_submodular.py) exponentiate four times each cost for
exact rational comparison on all \(8\times64\) cases and predict the sharp
count result from the independent sign bank at three biases. The chosen
offset is preparation independent but nonadditive. It leaves all slopes
unchanged. The agreement predicts a second record on this support. The
auxiliary centres, absolute offset and any correspondence to measured
proper areas or fixed volumes still require independent calibration.

### Which weights are forced?

Require one fixed offset for **all eight sharp orders**, with one lower
and one positive per matched pair. Allow any sum of independent stars
with nonnegative equal spokes within each star. Use cost zero on the
empty region. In this class the displayed \(K\) is the coefficientwise
minimum **if the offset itself must also be such a cut**.

To see this, reduce to even sizes. A single spoke contributes zero.
For three or five terminals, omitting each in turn and summing the
resulting stars gives \((|S|-1)T_S\), by counting the smaller side.
The 31 even coefficients of a cut \(F\) are unique.

* The coefficient of \(T_{ij}\) is
  \((F_i+F_j-F_{ij})/2\). Larger even stars give zero here.
* On three distinct terminals put
  \(I_3(i,j,k)=F_i+F_j+F_k-F_{ij}-F_{ik}-F_{jk}+F_{ijk}\).
  Then \(-I_3/2\) sums the three coefficients of \(T_{\bar e}\)
  with \(e\) inside the complementary triple. These triangle sums
  determine every pair weight. If all sums for a difference \(h\)
  vanish, subtract the sums on \(ijk,ij\ell\). For fixed \(k,\ell\)
  the four numbers \(h_{ik}-h_{i\ell}\) therefore sum to zero in
  every pair, so all vanish. Every weight is equal and hence zero.
* Subtract those two families. Any singleton now reads the coefficient
  of \(T_V\).

For sharp \(Z\) alone an unlike pair in \(O\) has coefficient
\(-L/2\), and every word has full-star coefficient \(-c/2\).
Thus the offset must supply at least \(L/2\) per nonmatching pair
and \(c/2\) on the full star. The displayed construction attains both.
If offsets may be arbitrary tables, one can also subtract the fixed
\((\ln3/4)\sum_{e\in M}T_{\bar e}\) from both sides. These bounds
concern the even coefficients. They count neither general networks
with coupled centres nor physical degrees of freedom. The
[independent inversion](test_q_submodular.py) solves all 31 cuts
using separate rational columns for \(\ln2,\ln3\).

### A held test using seven regions

Pair interfaces alone give \(I_3(A,D,B)=0\), even with arbitrary
varying weights. Sharp \(Z\) gives zero when the three labels agree
and \(-c\) otherwise. Hence its mean gives \(-c(1-p/2)\). No fixed
offset removes this change. A graph cut representing it needs an
additional free vertex or another departure from pair interfaces.

Seven nonempty regions are minimal for a linear identity on arbitrary
pair cuts of these six terminals. Put J outside by complement. The
cuts span the five membership bits and their pair products, since
an edge reads \(x_i+x_j-2x_ix_j\). Add a coefficient at the empty
region to annihilate constants too. A nonzero signed table annihilating
all polynomials of degree at most \(d\) needs at least \(2^{d+1}\)
points. For constants it needs two. Slice a varying bit both ways.
Each nonzero slice annihilates through degree \(d-1\) by multiplying
by that slice's indicator. Take \(d=2\).

For an independent optical test, freeze a clock, range and area rule
on these six homes before varying \(p\) from \(1/4\) to \(3/4\).
If one common factor converts the proposed cuts into areas, the seven
readings must give \(\Delta I_3/\Delta F_{AD}=-c/(2L)\), since the
two changes in nats are \(c/4\) and \(-L/2\). This tests the finite
area assignment beyond stationarity at a point. A
[return calibration](../row_27/q_triangle.md) would have to transfer
to these particular holders and resolve endpoint delays independently.
