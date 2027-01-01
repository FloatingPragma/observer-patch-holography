# Three answers rule out a common diffusion

**2a and 2b · Two bounded Level 202 placements.** W, P and Z can keep just three answers from their [squared circulation](../../README.md) at each matched cut. Is it 9, 10 or something else? Every yes/no grouping of these three answers separately admits a continuous reversible Markov explanation, even for arbitrarily long histories under the specified continuation. The three answers together exclude such an explanation in two steps on the [paired tour](../../../half_step/README.md).

The [earlier test](../../../half_step/PROOF.md) used the full nine readings. Here the exclusion uses four counts after the starting census. It needs no inference of the command frequencies or transition matrix.

## A test with one count left out

Use the calibrated leaf words to match cuts 14 receipts apart on N’s book. W, P and Z retain the signed circulations for segmentation. Give the test only $D=+1,-1,0$ for the three answers above and set $S=|D|$. For each of the 20,736 two-step windows multiply the starting value by the value one or two steps later, then sum over starts. Each placement gives the same counts.

| Statistic | Start | 14 receipts | 28 receipts |
|---|---:|---:|---:|
| Both marked, $S$ | 4,608 | 1,632 | 1,194 |
| Same mark minus opposite mark, $D$ | 4,608 | 1,440 | **486** |

Leaving out the bold count, the others require **at least 494** under the proposed diffusion. This is a retrospective exact comparison on a programmed census. The placements repeat the commands.

Suppose a stationary reversible classical Markov process, possibly with hidden variables, gives these readings at equal intervals. Its half-interval operator is a self-adjoint positive contraction. For either statistic $f$, the sums at zero, one and two steps are moments of $1,x^2,x^4$ against a positive measure on $0\le x\le1$, scaled by the census size. The half-step sum is the moment of $x$. It must be at least as large for $S$ as for $D$ since $S=|D|$.

Take $r=2/5$, $s=3/5$. Bound $x$ from above for $S$ and below for $D$ using

$$
U(x)=\frac{r^2(1+2r)+(1+2r+3r^2)x^2-x^4}{2r(1+r)^2},
\qquad L(x)=\frac{3s^2x^2-x^4}{2s^3}.
$$

The numerators of $U-x$ and $x-L$ are $(x-r)^2(1-x)(x+1+2r)$ and $x(x-s)^2(x+2s)$. Thus the sum for $U$ on $S$ must exceed or equal that for $L$ on $D$. Substitution requires the last count to be at least $3021867/6125>493$. At 486 even the upper bound on the mean conditional probability of switching marks halfway, averaging the two equally frequent marked starts, is $-557/301056$.

## Why one yes/no grouping cannot do this

Assume independent draws of paired tickets between commands and uniform starts. Up to exchanging yes and no, mark either 9 alone, 10 alone or both. From **each** marked start the [four projections](../../../half_step/PROOF.md#at-the-enrolled-cuts) give the return probability at lag $k$ as $\sum_{j=0}^3 w_j v_j^k$ with

$$
v=(1,7/16,1/4,1/16),\qquad
w=(1,2,4,2)/9\ \text{for either singleton},\quad
w=(2,1,2,4)/9\ \text{for both}.
$$

Construct a separate four-point equilibrium process for each question. Mark point 0. Give the nested sets $C_j=\{0,\ldots,3-j\}$ equilibrium masses $w_0/\sum_{i=0}^j w_i$. For $j=0,1,2$ independently redraw from equilibrium within $C_j$ whenever inside it, at Poisson rate $\log(v_j/v_{j+1})$. Every redraw is reversible.

Write $P_j$ for conditional averaging inside $C_j$, leaving other points unchanged. These nested projections have $P_3=I$. The generator $\sum_{j=0}^2\log(v_j/v_{j+1})(P_j-I)$ gives one-step factors $v_j$ on $P_j-P_{j-1}$ for $j\ge1$, with constants fixed. At 0, $P_j(0,0)=\sum_{i=0}^j w_i$, giving precisely the stated return law. In both processes the probability of marks at selected times is $w_0$ times the product of the return probabilities over successive gaps. Inclusion-exclusion therefore matches every binary word. The archive checks all eight three-letter words per grouping.

## With all nine readings

For the [measured family](../README.md) $T=J+\sum_i\lambda_i Q_i$ with positive factors, an exact criterion for a homogeneous continuous Markov process **on these nine reports** at fixed intervals is

$$
\min_i \lambda_i^3 \ \ge\ \prod_i\lambda_i.
$$

Sufficiency follows because each off-diagonal pair agrees on exactly one question $i$, so the corresponding entry of $\log T$ is $\log(\lambda_i^3/\prod_j\lambda_j)/9$. Rows sum to zero. For necessity let $e^G=T$ for any Markov generator, even irreversible. It commutes with $T$. Group the $m$ questions sharing a value $\lambda$. Taking determinants on that eigenspace gives $\sum_i\operatorname{tr}(GQ_i)=2m\log\lambda$ over the group, since the constant direction contributes zero. For each question the sum of off-diagonal rates between reports agreeing on it is $3\operatorname{tr}(GQ_i)-\operatorname{tr}G$. Summing gives $2m\log(\lambda^3/\prod_j\lambda_j)\ge0$.

The ratio is **16/7** for the independent control and **1/7** for the paired tour. The same criterion covers equilibrium reversible hidden processes with independent identically distributed durations independent of the process, given the measured second lag $T^2$. By the [two-lag argument](../../../half_step/PROOF.md), each contrast has a single decay rate $E_i$ with $\lambda_i=\mathbb E e^{-tE_i}$. Nonnegative off-diagonal derivatives require $3\max E_i\le\sum E_i$. The increasing concave function $g(E)=-\log\mathbb E e^{-tE}$ vanishes at zero. Thus $g(E_i)\ge E_i g(\max E)/\max E$ for positive maximum, giving the same inequality on $g(E_i)$. Fixed intervals supply the converse.

Run [the check](check.py) with `python3 -IBS check.py`. It scores the three answers before opening N’s test book. The three-answer bound alone assumes equal intervals. General hidden irreversible processes, waits conditioned on the reports and the actual discrete command chain remain alternatives. None of these counts establishes a physical half-interval, wave frequency or energy.
