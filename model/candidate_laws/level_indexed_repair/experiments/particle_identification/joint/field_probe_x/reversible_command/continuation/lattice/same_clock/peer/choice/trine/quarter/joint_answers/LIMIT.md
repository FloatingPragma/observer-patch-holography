# Exact limits for one release

**2a · No Hilbert space assumption for the limits.** The inputs are the positive and negative [sharp preparations](../README.md), the additional pair T and the four [timing preparations](../../../../two_returns/orbit/source/DETECTOR.md) with their opposites. The last four are named slow0 to slow3 according to the number of units at S. For a binary question write its column of signed means on the positive inputs as C. Reversing the preparation sign negates C. The targets Z and M are columns 0 and 4.

Require two reported signs on every trial. Their means must equal x times Z and y times M, for **each input of either sign**. Take x,y between zero and one. Thus x=1 preserves every Z probability, and x=0 gives a fair first answer. For equally sharp answers write x=y=λ.

## Why adaptive questions also have a bound

Use the [first-payment argument](../PROOF.md#what-can-reach-the-readers) on the same private writers. Only the first member to pay in each pair can export an independent sign. Even if the controller sees that sign perfectly, the other member has by then lost its alternative. Complete any early stop with ignored queries. For each split the four orientations give any two queried signs uniformly, also when the second query depends on the first. Thus the first two answers and any independent choices label paths with probabilities independent of the preparation.

On a path the last answer can reveal at most the product at one of the eight settings. A reported sign can copy the product, reverse it or be constant. Use half the difference of that answer's means on opposite inputs to remove constants. Therefore the two columns of half-differences must have the form

$$
A=\sum_j a_j C_j,\quad B=\sum_j b_j C_j,\quad
\sum_j\max(|a_j|,|b_j|)\le1 .
$$

The last bound counts each path once, even if it informs both outputs. This proof allows all later exterior questions, changed routes and independent randomization. No preparation label, private book or extra copy is available. All column evaluations below are [checked on the measured table](read.py).

## Two different limits

**Five sharp pairs.** For a column V set $f_{ij}(V)=2(V_i-V_j)/3$, with i,j denoting positive input rows from Z, M, N. For each of the eight C columns the absolute value is at most one. Apply $f_{ZN}$ to A+B and $f_{ZM}$ to A−B. The two results are x and x+y. Their sum is bounded by $\sum_j(|a_j+b_j|+|a_j-b_j|)\le2$. Exchanging Z and M gives the other inequality. Hence

$$2x+y\le2,\qquad x+2y\le2.$$

The corner λ=2/3 is achieved with an independent equal census of Z, M, N. On the three choices return (c,−c), (−c,c), (−c,−c), respectively. The signed means obey Z+M+N=0 on the five pairs, T, slow0 and slow1. The other corners use a single setting and fair answers. Mixing realizes the whole polygon.

Without any independent variation or extra memory from other trials, a deterministic controller has just four equally weighted first-two-sign paths. Thus each coefficient is a multiple of 1/4. Since $f_{MN}(B)=b_4-b_7=y$, equal λ is a multiple of 1/4. The sharp-only limit drops to 1/2. The [delayed experiment](README.md) attains it.

**Include slow2 and slow3.** Set $g(V)=-V_{\mathrm{slow2}}-V_{\mathrm{slow3}}$. On the eight columns g is +1 at Z, −1 at setting 3 and zero elsewhere. Meanwhile $f_{MN}$ is +1 at M, −1 at N and zero elsewhere. Their supports are disjoint. Hence

$$x+y=g(A)+f_{MN}(B)\le\sum_j\max(|a_j|,|b_j|)\le1.$$

Choosing one setting and giving a fair answer for the other achieves every point of this triangle if independent choices are available. The delayed experiment achieves its midpoint with no independent selector. At full Z contrast a second unbiased answer must have zero M contrast. At λ=2/3 the earlier equal census fails by 1/6 in each signed mean on the two additional positive preparations. [Sharp bounds allowing error](ERRORS.md)

## A specific missing measurement

Take just the sharp panel. In the [positive matrix representation](../PROOF.md#the-two-trines), on the common support $Z^2=M^2=N^2=I$ and $Z+M=-N$. Therefore $(Z-M)^2=3I$. The signed operator $Q=4(Z-M)/7$ has $Q^2=48I/49$. Both effects $(I\pm Q)/2$ are strictly positive. Such a binary test would give **13/14** positives on Z+ and **1/14** on M+.

But even one unrestricted exterior answer has a positive-fraction difference on those two inputs of at most **3/4**. This follows from the same path bound, since $|C_{j,Z}-C_{j,M}|\le3/2$ for each setting. The proposed difference is **6/7**. The gap persists for errors smaller than 3/56 in each positive fraction. If Q were available, using it with weight 7/11 and returning opposite signs, or using −N with weight 4/11 and returning equal signs, would give λ=8/11, beyond 2/3.

This identifies one concrete failure of physical access to the full positive effect interval on these preparations. A positive representation of the smaller table is consistent. The [operational Born theorem](../../../../../../../../../../../../../../../../Lean/EventAlgebra/OperationalBornBridge.lean) still needs the extension or the relevant complete measurements justified. A larger apparatus would need to show which additional operation it makes available while preserving the input calibration.
