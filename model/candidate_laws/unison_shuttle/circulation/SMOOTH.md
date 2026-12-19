# What survives at coarse angular resolution?

**Both L3 histories support a positive average magnetic
response on the first 15 graph modes in every quarter.**
For the first three modes, every unit direction has a
smaller average response in the last quarter than in the
first. A common scalar gain fails in each quarter. This
gives a constraint on an effective field at this resolution.

[Comparison](SMOOTH_PLAN.md) · [Receiver 0](smooth.py)
· [Readings](smooth.json) · [Receiver 1279](audit_smooth.py)
· [Controls](test_smooth.py)

## 1 · What changes when the observer changes resolution?

Keep all the measurements from each [settlement](L3.md).
Receiver 0 uses the corner adjacency in its delivered chart.
No distances enter. Use the first $r$ nonconstant orthonormal
eigenvectors $U$ of the unweighted graph Laplacian, from
smoothest to roughest. The first eigenvalue above zero is
0.0674931 with multiplicity three. The next is 0.2006431.
All five cutoffs have gaps. Rotating the basis inside a
retained space preserves the tests.

At label $t$ the [trace calibration](SLOPE.md) predicts a
second variation for a central loop displacement $U b$,

$$
b^\top Q_t b,\qquad Q_t=U^\top\operatorname{diag}(k_{ti}/m_i)U,
$$

where $m_i$ is the corner degree. The observer estimates this
matrix from the two real trace channels at each corner. Use
the mean over aligned origin labels, each a reference interval
of $\pi/(6\log 3)$. The origin labels do not measure the time
for transport between corners. A quarter here divides an
observed record by length after its seal.

## 2a · Which predictions hold in each history?

The table gives lower and upper limits on the response in
**every unit direction** in the chosen space. Limits are
rounded outwards. The panels were chosen after inspecting
other trace summaries. The allowance is for this specified
follow-up, with no pooling between deliveries.

| Settlement and labels | First 3 | First 15 | First 35 |
|---|---:|---:|---:|
| 717002, all | 0.0253 to 0.0328 | 0.0185 to 0.0417 | 0.0140 to 0.0460 |
| 717002, 1–1097 | 0.0462 to 0.0577 | 0.0356 to 0.0733 | 0.0284 to 0.0818 |
| 717002, 3292–4388 | 0.0096 to 0.0174 | 0.0014 to 0.0264 | −0.0050 to 0.0326 |
| 818010, all | 0.0747 to 0.0840 | 0.0626 to 0.0936 | 0.0511 to 0.1011 |
| 818010, 1–128 | 0.0823 to 0.0965 | 0.0691 to 0.1099 | 0.0538 to 0.1233 |
| 818010, 386–514 | 0.0662 to 0.0773 | 0.0454 to 0.0958 | 0.0270 to 0.1099 |

On 717002 even the weakest first-quarter direction in the
three-dimensional mode space exceeds the strongest last-quarter
direction by more than 0.0288. On 818010 the gap exceeds
0.0051 using unrounded limits. Of 50 matrix bounds, only the
24 and 35 mode spaces in the last quarter of 717002 have
unresolved signs. A negative lower limit alone cannot
establish a negative direction.

A scalar response in the first three modes would give zero
for the three off-diagonal entries and the two diagonal
differences. Take these five linear combinations of the 642
readings and whiten with their actual covariance. The sum of
squares for a panel mean, standardized for its length, has
five chi-square degrees of freedom under that hypothesis.
Even the smallest statistic, 39.66 on the final quarter of
818010, gives a tail below $1.8\times10^{-7}$. A second test
allows the scalar to vary on every label and sums the
separate squared contrasts. The two statistics are 32,286.08
on 21,940 degrees of freedom and 3,500.01 on 2,570. Scalar
response fails on each history. A spatially varying medium
can give these contrasts even with an isotropic local law.

### Error calculation

For $T$ labels use independent real channel errors conditional
on the path as in the [current comparison](SOURCES.md).
The estimated mean matrix error is $\sqrt{v/T}\,A(g)$, with
$v=97/300$, $g$ a standard Gaussian vector and
$A(g)=U^\top\operatorname{diag}(g_i/m_i)U$. Write $p_i$
for the squared norm of row $i$ of $U$. Then

$$
s=\mathbb E\|A(g)\|_F^2=\sum_i p_i^2/m_i^2,\qquad
\|A(g)\|_F^2\le\sum_i p_i g_i^2/m_i^2\le L\|g\|^2,
\quad L=\max_i p_i/25 .
$$

The first inequality drops a projection. The squared
Frobenius norm has the law of a sum of independent squared
standard Gaussians with weights adding to $s$ and bounded by
$L$. For $0<z<1/(2L)$ the log moment generating function of
that sum centred at $s$ is at most $z^2Ls/(1-2Lz)$, by
expanding $-\log(1-2z\lambda)$ for each weight $\lambda$.
Taking $z=\sqrt{x}/(\sqrt{Ls}+2L\sqrt{x})$ bounds the upper
tail at $s+2\sqrt{Lsx}+2Lx$ by $e^{-x}$.
Thus one error radius

$$
\sqrt{v/T}\,[\sqrt{s}+\sqrt{2L\log(62/0.01)}]
$$

covers the extremes and every intermediate unit direction.
Use 0.01 divided over these 50 bounds and twelve scalar tests.
Receiver 1279 independently rebuilds the graph from triangle
cooccurrence, uses a different eigensolver and checks the
trace-free contrasts with the full covariance.

## 2b · Implication for an observer's spatial description

A [negative microscopic direction](MIXED.md) can coexist
with a positive response on the smooth modes averaged over
many labels. This calculation changes both scale and time
resolution. It does not separate their effects. It holds
other modes fixed while varying the selected ones. A
dynamical elimination of unresolved modes could give a
different answer.

The smooth triplet belongs to the graph of the entire
survey. Its connection to the carrier's local rank-three
band remains open. A triplet of angular patterns is compatible
with a surface. In particular the falling response could
come from changes in the material or in the distribution of
loop readings. Interpreting it as expansion would require an
independent length and clock comparison. A viable description
must still predict propagation and the response of matter and
light to the same source.
