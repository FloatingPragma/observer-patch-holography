# What 33 can predict from two local reports

**2a and 2b · OPH-15, OW-26 and OW-27 calibration.** On the three [FRAMES](FRAMES.md) schedules, 33 and 38 can reconstruct all 18 mixed contact frequencies from the 13 frequencies in their two local tables. This works even on D2, where the work matrix misses every mixed frequency.

Changing the replacement rule at 37 from D1 to D47 gives a second test. **To keep the same transverse line for two signed comparisons, the divisor at 37 must grow by $54/47$** if the divisor at 35 stays fixed. The fraction of calls that fail to return supplies exactly that ratio. In those units 33 predicts how much a signed reading changes at 38. The comparison leaves the other transverse direction untested.

[Exact replay](local.py) · [Acquisition and records](FRAMES.md#restoring-agreement-at-unchanged-rates) · [Reference law](../../../../SPEC.md)

## Thirteen local readings predict the other eighteen

Use the same settled Level 2 opening, seed 1492, 14 million at 58, seventeen workers. One travelling unit starts at 33. The laboratory supplies the cuts at failed calls and the stated replacement policies on the issue books of 1, 37 and 7. Count one vote per completed trial over a closed period. Each worker uses its own receipts and issues. The observers match payment ordinals after the fact. A link is marked when either endpoint last paid the other. Keep the last report at 38 across trials which do not visit it.

Let $S$ denote a mark on $33\to38$ and $a=\Pr(S)$. Let $X$ require marks on a nonempty subset of 33's two other links, to 96 and 0. Define $Y$ at 38 using 35 and 37. Each observer gives the seven inclusion frequencies on its three links. They share $a$. For each of the nine pairs of subsets put
$$
 x_0=\Pr(X\mid\neg S),\qquad y_0=\Pr(Y\mid\neg S).
$$
The predictions are
$$
 \Pr(XY)=\Pr(X)y_0+x_0\Pr(Y)-x_0y_0,\qquad
 \Pr(XYS)=\Pr(XY)-(1-a)x_0y_0 .
$$

**Why the formula holds.** Separate three cases by the last doors. Neither centre paid the other last, 33 paid 38 last, or 38 paid 33 last. A mutual last payment cannot occur. In each case the two outer reports factor. When one centre points across, the receiving centre has its same outer distribution as in the first case.

To see this, fix the last door $h$ at 33 and consider the corresponding point of each turn on that book, before selecting failures. The two latest inward bits from 96 and 0 have a distribution independent of the last door and two inward bits at 38. Indeed 38's period in calls is coprime to 123 and 81. The two other periods share a factor three, but 0 gives 13 returns in each residue class. Thus the two factors have the same respective laws for each choice of $h$, including the shifts for arms still to be called. See the [period count](FRAMES.md#restoring-agreement-at-unchanged-rates).

For $h=96,0$ a cut requires the bit for that arm to be zero. The last door of 38 then separates the first and third cases without further restricting the left factor. For $h=38$ a cut requires the last door of 38 to differ from 33, exactly the same restriction on the right factor as in the first case. This proves both assertions. Average the three products, using that in each case at least one conditional mean is $x_0$ or $y_0$. The first case alone gives the subtracted term.

| Schedule | All five marked | Mean marks at 33 given a mark to 37 |
|---|---:|---:|
| D1 | $6704/112213$ | $2991643/1621905$ |
| D2 | $66977/1292065$ | $729935/401956$ |
| D47 | $3159424/60727055$ | $34372735/18931984$ |

These are retrospective tests. The replay withholds the mixed entries in making each prediction and checks the result on the same archived periods. **The factorization matters.** Keep 33 pointing to 38 and 38 to 35, with 0 pointing inward and 35 outward. In the two by two table of inward bits from 96 and 37 move a small equal mass from each off-diagonal cell to each diagonal cell. Every report remains legal. Even the local tables split by direction are unchanged. The five-mark probability increases. This is a rival coupling of the reports, with no claim that the schedule produces it.

## A signed change visible at both ends

Use the [signed path counts](FRAMES.md#the-signed-comparison) with shared column $s=33\to38$ and outer links oriented away from their centres. Write $K$ for their mean on D1 and D47, where it equals the work response. Then $K_{ss}=a$. For an outer row $i$, $K_{is}$ has a simple local reading. Count the fraction of **all** cuts on which $S$ is absent and the local centre points to $i$. Take a plus sign at 33 and a minus at 38. These are exactly the signed traversals remaining after the two endpoint paths are subtracted.

Let $q_i$ be the fraction of calls from the parent to $i$ that fail to return, read independently on the parent book. Put
$$
 q_L=(25/41,14/27),\qquad q_R=(185/329,q_{37}),
 \qquad Q=\sum q_L,\quad P=\sum q_R,\quad D=Q+P+QP .
$$
Here $q_{37}=1/2$ on D1 and $27/47$ on D47. Eliminating the four outer branches from the [work equations](FRAMES.md#the-response-used-for-the-prediction) leaves diagonal entries $1+Q,1+P$ and off-diagonal $-1$ at the two centres. The inverse gives
$$
 a=\frac{Q+P}{D},\qquad x=K_{Ls}=\frac{Pq_L}{D},\qquad
 y=-K_{Rs}=\frac{Qq_R}{D},\qquad K_{LR}=\frac{xy^T}{1-a}.
$$
For example each outer contrast after elimination has coefficient $q_i$ on its parent, so its cross term with the opposite parent is $q_i/D$.

The signed change has a separate prediction. Write $\Delta$ for D47 minus D1. Only the diagonal at 37 changes in the six-worker matrix before inversion. The identity $B^{-1}-A^{-1}=B^{-1}(A-B)A^{-1}$ gives rank at most one for $\Delta K$. Since $\Delta a\ne0$,
$$
 \Delta K_{ij}=\frac{\Delta K_{is}\,\Delta K_{sj}}{\Delta a}.
$$
For outer links to 96 and 37 this predicts $5601456315/637940555318$. Only local differences and the common mark rate enter. The replay checks every entry.

## Which axes can be aligned?

Take each local work block as a Gram matrix in its own three-dimensional space. Project the two outer arms at each end perpendicular to the shared directed ray. They remain a basis of their plane since the blocks are positive definite. Describe a transverse vector by the pair of its inner products with these projected arms. Proportional pairs describe the same line.

The cross block after projection is
$$
 K_{LR}-K_{Ls}K_{sR}/a=\frac{xy^T}{a(1-a)} .
$$
This identifies one transverse line at each end, represented by $x$ and $y$. The shared ray and these lines can be compared after normalization. Test whether the **change** of the projection coefficients $c_i=K_{is}/a$ can be aligned by the same transformation. Here the change is a pair of readings applied to a fixed endpoint's projected basis. No equality of the two endpoint metrics is assumed.

Take either endpoint. Put $v=\Delta K_{:s}/\Delta a$ and $t_i=v_i-c_i$. Then $\Delta c$ is a nonzero scalar times $t$ on each side. Direct substitution gives
$$
 v_L=-q_L/Q,\qquad v_R=\frac{D e_{37}-(1+Q)q_R}{Q},\qquad e_{37}=(0,1).
$$
Thus the two by two determinants satisfy
$$
 \det[x,t_L]=0,\qquad \det[y,t_R]=q_{35}=185/329 .
$$
The two lines coincide at 33 and differ at 38. Even an invertible linear map cannot align both. This obstruction applies to the raw coefficients under the stated identification.

### A relative scale forced by the test

Use positive divisors $f_i$ on $c_i$, held fixed on unchanged arms. Use primes for D47. To express the difference in D1 arm units form $f_i(c'_i/f'_i-c_i/f_i)$. For that pair at 38 to be proportional to $y$, which is proportional to the original $c_R$, the two component ratios must agree. Since 35 is unchanged, this forces
$$
 \frac{f'_{37}}{f_{37}}=\frac{c'_{37}c_{35}}{c_{37}c'_{35}}
 =\frac{54}{47} .
$$
The same condition follows using D47 units. Among powers of the measured loss fraction only $f_i=q_i^1$ works. This comparison leaves arbitrary fixed gains and the behavior at other rates open.

With $b_i=c_i/q_i$ the local readings are $P/(Q+P)$ at 33 and $-Q/(Q+P)$ at 38. **All four changes are identical.** From 96 alone,
$$
 \Delta b_{96}=\frac{22289587803}{1316301541265}.
$$
Withholding the new signed count at 37, the old count, the new common mark frequency and the two loss fractions give
$$
 K'_{37,s}=a' q'_{37}\left(\frac{K_{37,s}}{a q_{37}}+\Delta b_{96}\right)
 =-\frac{236061}{1292065}.
$$
Direct counting gives that result. Holding the divisor fixed misses it. The change in either endpoint's own arm units is now $q_i\Delta b_i$, a positive multiple of $x$ or $y$ on its side.

For each endpoint a proper rotation can therefore align both **normalized** comparisons. Given handed frames, map the shared unit ray and the unit transverse vector at 38 to their counterparts at 33. Their cross product specifies the remaining axis. Its sign relies on handedness and its response is unmeasured. A reflection agrees on both tested directions. The signed amplitudes still have the [unequal transverse singular values](FRAMES.md#the-signed-comparison), and D2 still fails the symmetric signed test. Nothing here identifies a spatial metric, measures a gravitational response or determines a quantum update.

Run `python3 -IBS local.py`. It replays `frames.py` and uses exact fractions. In the model environment `python3 -IB local.py --acquire` also repeats the D1 and D47 acquisitions.
