# Can P rescue a decay by changing the reading?

**2a · Three successive intakes suffice.** In these [288 releases](../../README.md), observer P can replace the size of each intake by any real number of its choice, using the same rule throughout. Every nonconstant choice gives **negative covariance two groups apart**. A self-adjoint Euclidean transfer for a reflection-even reading requires a nonnegative value. The conclusion includes nonlinear choices such as the square of the difference between the size and two.

P is 662994 or 1728332 on the two bounded Level 202 placements. It counts incoming payments between successive groups of three issues, reading the size at the start of the next issue group. It needs no payer names. We use the [earlier sampling](../README.md) with equal weights on the releases and on starting groups 40 through 47. Every lag uses actual later readings. The 2,304 nine-reading windows have the same distribution under reversal and when moved eight groups later. Within each release a one-group shift also preserves the distribution over origins by the measured repetition. This is a retrospective test on overlapping windows.

## A rule that looks like decay for one step

Assign 2 to a single receipt, 0 to two receipts and 1 to three. The normalized covariance is **855/20503** at one step. A stationary reversible process can reproduce that value and the marginal frequencies by keeping the last size with that probability and otherwise drawing afresh from the marginal. Its transfer fixes constants and multiplies every centred contrast by that positive ratio. Two steps predict the square of the ratio. P measures **−1577/20503**. This control matches a scalar correlation, leaving the full adjacent pair table unconstrained.

## The sharp bound for every scalar

Write $x=f(1)-f(2)$ and $y=f(3)-f(2)$. These four counts at each lag determine the covariance because size two contributes zero after subtracting the baseline $f(2)$.

| Lag | 1 then 1 | 1 then 3 | 3 then 1 | 3 then 3 |
|---|---:|---:|---:|---:|
| 0 | 364 | 0 | 0 | 652 |
| 1 | 0 | 220 | 220 | 0 |
| 2 | 0 | 144 | 144 | 152 |

Subtract the squared mean $(364x+652y)^2/2304^2$. For $z=(x,y)^T$ the variance and negative lag-two covariance have the forms $z^TVz/331776$ and $z^TMz/331776$, where

$$
V=\begin{pmatrix}44135&-14833\\-14833&67319\end{pmatrix},
\qquad
M=\begin{pmatrix}8281&-5903\\-5903&4681\end{pmatrix}.
$$

Both matrices are positive definite. The largest possible normalized lag-two covariance is $-r$, where $r$ is the smaller root of

$$
\det(M-rV)/1152=2388113r^2-511238r+3401=0.
$$

Thus $0.006873<r<0.006874$. A null vector of $M-rV$ attains the bound. For a self-adjoint transfer $T$, a centred vector $v$ instead gives $C(2)=\|Tv\|^2$. Even hidden memory cannot give the measured sign under that hypothesis.

## Give the releases arbitrary weights

Keep the eight origins equally weighted within each release. For the observed words $C(8)=C(0)$. Moreover

$$
C(8)-C(2)=\frac{1}{16}\,\mathbb E_{\rm releases}
\sum_{i=0}^7 (f(N_i)-f(N_{i+2}))^2
\ \ge\ \frac{(\max f-\min f)^2}{16}.
$$

To check the bound take the four observed cycles up to rotation. Count the unordered unequal pairs two groups apart. Each count multiplies the squared difference between the corresponding values.

| Cycle | Releases | 1 and 2 | 1 and 3 | 2 and 3 |
|---|---:|---:|---:|---:|
| 12321323 | 76 | 2 | 2 | 2 |
| 12322223 | 68 | 1 | 1 | 3 |
| 13222232 | 68 | 1 | 1 | 3 |
| 13222223 | 76 | 2 | 0 | 2 |

Scale the largest difference to one. If its pair count is $d$ and the remaining counts are $a,b$, minimizing over the third reading gives $d+ab/(a+b)\ge1$. Concentrating the weight on the last word with $f(2)$ halfway between the other values gives equality. A self-adjoint contraction requires $C(8)=\|T^4v\|^2\le\|Tv\|^2=C(2)$. Even after reweighting, one of those covariances would have to change by at least the squared range divided by 32.

## Scope and replay

An attempted extrapolation from groups 40–55 to 56–71 fails on **32 releases**, exactly the `zero` setting with its [later grant](../../meter.py). Groups 40–55 do repeat at 48–63 on every release. The exclusion concerns a fixed scalar of the current size, these group clocks and the stated empirical distributions. Other sampling clocks, a reading that uses history, and uncertainty about how these books sample a wider population need separate tests. This supplies no excitation energy. The [positive donor experiment](../../../../../../../README.md) has a different preparation.

Run `python3 -IBS test_intake.py` here. The [tests](test_intake.py) verify both archive digests and replay all 5,615,711 payments through settlement before computing the counts.
