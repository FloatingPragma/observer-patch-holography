# A stronger three-source bound from opposite parities

**[PC-011629](https://openrsi.foundation/openrsi-physics/commons/p/PC-011629/) · 2a · conditional theorem.** Three outer laboratories have two settings and two signs each. Their independent quantum sources meet at a single relay without a setting. Count every attempt, including failed reports. For a relay that fails independently of the incoming systems, how often must it succeed for the recorded products to distinguish independent classical sources from shared randomness?

Use the [star test](STAR.md#what-the-observers-record-and-compare). The full correlations are the label frequencies $P(b)$ and the products $E_b(x)$ of all three signs weighted by the respective labels. For the table before erasure write
```math
\widehat E_b(t)=2^{-3}\sum_x(-1)^{t\cdot x} E_b(x),\qquad L(t)=\sum_b|\widehat E_b(t)|,\qquad M(t)=\sum_b\widehat E_b(t).
```
Here t and x are triples of bits. Assume shared classical randomness explains the full correlations, equivalently $\sum_t|\widehat E_b(t)|\le P(b)$ for each b. Call this condition (b). The relay keeps its original label with probability $\eta>0$ and gives a separate failure label otherwise. The target erasure is independent. A competing classical model can use every source variable to select its successful reports.

**Result.** For $M=0$ the full correlations after erasure admit an independent classical model whenever
```math
\eta\le c=\frac{\exp(1/6)}{\sqrt8}=0.4176739\ldots>\frac5{12}.
```
For [unbiased tables](STAR.md#the-criterion) this holds for the complete table. Unbiased here requires the mean product for **every nonempty proper subset** of the laboratories to vanish given each label and setting. In that case independence of the quantum sources implies $M=0$. The [three-source construction](STAR.md#what-is-open) puts the best universal constant in this class at most $8(3+\sqrt3)/81=0.46736\ldots$. The exact constant remains open. A test for nonzero M follows below.

**Further result.** [The two-sided bound](THREE_SOURCES.md) improves the guaranteed success rate to $4/9$ for both parities together and reduces the upper limit to below 0.447051. It uses the two entropy estimates and the single-parity calculation below.

## What a relay can learn about two products

For each laboratory i write $A_{i,x}$ for the difference of its two effects. Use the local dilation in [Lemma 1](STAR.md#quantum-sources) so that $A_{i,x}^2=I$. Put
```math
O_{i,s}=(A_{i,0}+(-1)^s A_{i,1})/2,\quad O_t=\bigotimes_i O_{i,t_i},\quad q_i(s)=\mathrm{Tr}(\rho_i^{\rm out} O_{i,s}^2),
\quad q(t)=\prod_i q_i(t_i).
```
The local squares sum to I, so each $q_i$ is a distribution. The two local operators anticommute. Thus $O_t$ and $O_u$ anticommute whenever the two lists differ in an odd number of places, equivalently when they have opposite parities.

Let $R_b$ be the outer state conditioned on the relay label, multiplied by the label probability. Then $\sum_b R_b=\bigotimes_i\rho_i^{\rm out}$, and $\mathrm{Tr}(R_b O_t)=\widehat E_b(t)$. Choose $e_{bt}=\pm1$ so that $e_{bt}\widehat E_b(t)\ge0$. On label b take the observable $V_b=\alpha e_{bt}O_t+\beta e_{bu}O_u$. For real $\alpha,\beta$ and opposite parities, Cauchy applied to the direct sum over labels gives
```math
 (\alpha L(t)+\beta L(u))^2
 \le\sum_b\mathrm{Tr}(R_b V_b^2)=\alpha^2 q(t)+\beta^2 q(u).
```
No joint measurement of incompatible outer settings is required. A zero q forces the corresponding L to vanish. Taking the coefficients to be $L/q$ with zero for $0/0$ proves
```math
 \frac{L(t)^2}{q(t)}+\frac{L(u)^2}{q(u)}\le1 .
```
The two maxima of $L^2/q$, one per parity, therefore fit below two probabilities $h_0,h_1$ summing to one. With $j(t)$ the parity,
```math
 L(t)\le\sqrt{q(t)h_{j(t)}} .
```
This step works for any number of independent quantum sources.

## Why three sources improve the bound

We show that some product distribution dominates $cL$ pointwise. This statement uses only condition (b) and the last inequality. If $L=0$ it is immediate. By the product optimization in [Theorem 3](STAR.md#a-relay-that-fails), it suffices to bound, for every distribution $\nu$ supported where $L>0$,
```math
 F=\sum_i H(\nu_i)+\sum_t\nu(t)\log L(t)\le -\log c .
```
The product optimization is a numerical identity for nonnegative L, independent of M. Use natural logarithms. Put $J=\sum_i H(\nu_i)$, $S=\log8-J$ and take p to be the mass of the less frequent parity under $\nu$. Write $H_2$ for binary entropy. The preceding bound on L and the cross entropy inequality applied to the three marginals and to the parity give the first of
```math
 F\le\tfrac12(J-H_2(p)),\qquad F\le J-H(\nu).
```
The second uses $\sum L\le1$ from (b). If $S+H_2(p)\ge1/3$ the first gives the result.

Otherwise $p<1/8$ and $H_2(p)\ge3p$ by concavity and $H_2(1/8)>3/8$. In particular $S\le1/3-3p$. To use the second bound let $C=\sum_t\nu(t)^2$ and take the more frequent parity even by relabelling a bit if necessary. Write $a_i=\mathbb E_\nu(-1)^{t_i}$. We have $\sum_i a_i^2\le2S$, since $\log2-H_2((1+a)/2)\ge a^2/2$ by the second derivative. Each pair expectation of the signs differs from the complementary single expectation by at most $2p$. Indeed they coincide on even parity. Parseval on the eight lists gives
```math
 8C\le1+(1-2p)^2+\sum_i\bigl[a_i^2+(|a_i|+2p)^2\bigr].
```
Using Cauchy on the three absolute values yields
```math
 C\le\tfrac14+\tfrac S2+p\bigl(-\tfrac12+2p+\tfrac12\sqrt{6S}\bigr)
 \le\tfrac14+\tfrac S2+\tfrac p4.
```
For the last step square $\sqrt{6S}\le\sqrt{2-18p}\le3/2-4p$. Jensen gives $H(\nu)\ge-\log C$. Thus
```math
 e^F\le8e^{-S}(1/4+S/2+p/4)
 \le(10/3)e^{-1/3}(1-3p)e^{3p}
 \le(10/3)e^{-1/3}<1/c.
```
The first expression on the right increases in S up to the allowed endpoint $1/3-3p$. Use $1-3p\le e^{-3p}$. Both the last strict comparison and $c>5/12$ follow from $e^{1/3}>25/18$ by the exponential series.

For $M=0$ the required product bound on the observed table is exactly domination of $\eta L$. [Theorems 1 and 2](STAR.md#the-criterion) now give the stated independent models.

## Allowing nonzero products when the relay is ignored

The same proof still gives a product distribution dominating $cL$ for a quantum table satisfying (b). The all-attempt data now need domination of $\eta L+(1-\eta)|M|$. Thus the result for **full correlations** extends whenever
```math
 \eta+(1-\eta)\max_{t:L(t)>0}|M(t)|/L(t)\le c.
```
For instance, if every ratio is at most $1/20$, success up to $22/57$ is covered. Factorization of M in Theorem 1 follows from the independent quantum sources. If $L=0$ then $M=0$ too. For larger ratios [Theorem 4](STAR.md#quantum-sources) still guarantees $1/\sqrt8$ without further testing. These bounds do not settle the universal biased case or the complete table with unrestricted lower moments.

## The sharp rate on one parity

Suppose $M=0$, condition (b) holds and L is supported on just one parity. **Then $4/9$ suffices even without a quantum assumption.** The second control below attains this constant. For an unbiased table the result again covers all entries.

It suffices to prove $J-H(\nu)\le\log(9/4)$ for every distribution on the four lists of that parity. Write their masses as $a,b,v,d$. Each marginal partitions the four lists into two pairs. All three partitions occur once, so
```math
 J=H_2(a+b)+H_2(a+v)+H_2(a+d).
```
The expression is symmetric in the four masses by reflection of binary entropy. In the interior the derivative of $J-H(\nu)$ on moving mass from b to a is
```math
 \log\frac{a(b+v)(b+d)}{b(a+v)(a+d)} .
```
Its sign is that of $(a-b)(vd-ab)$. At an interior maximum order the masses $a\ge b\ge v\ge d$. If $a>b$ the derivative for that pair is strictly negative. If $v>d$ the derivative for the bottom pair is strictly positive. Both contradict stationarity. Thus $a=b$ and $v=d$, giving $J=H_2(2a)+2\log 2$ and $H(\nu)=H_2(2a)+\log 2$.

Within a triangular face take $d=0$. The derivative for each positive pair vanishes only for equal masses. The three equal weights give $3H_2(1/3)-\log 3=\log(9/4)$. On an edge the two distinct words differ in exactly two places, giving $J-H(\nu)\le\log 2$. By continuity these cases cover the maximum. Applying $F\le J-H(\nu)$ proves the rate.

## Two checks on the method

**Why opposite parity matters.** Put $L=1/\sqrt8$ on 000 and 111, zero elsewhere. Even the product estimate $L(t)\le\sqrt{q(t)}$ holds with fair local q. Two equiprobable labels with opposite coefficient lists $\pm L/2$ satisfy (b), with $M=0$. Multiplying the two product constraints gives critical rate $1/\sqrt8$, attained by fair types. The two entries cannot satisfy the opposite-parity bound for *any* product q. Indeed $q(000)q(111)\le1/64$ and the sum of the two ratios $L^2/q$ is at least two.

**Where this argument stops.** Put $L=1/3$ at 011, 101 and 110, zero elsewhere, again with two opposite coefficient lists $\pm L/2$ and equal label probabilities. This satisfies (b) and the parity bound using $q_i(0)=1/3$ and $h_0=1$. The product model has critical rate exactly $4/9$. Multiply the three constraints and use $p_i(0)p_i(1)^2\le4/27$ for each i. Equality is attained by $p_i(0)=1/3$. Thus these two numerical bounds alone cannot prove a universal rate above $4/9$. Neither check asserts that such a table has a quantum star realization.

Run **python3 -IBS parity.py** for the [exact checks](parity.py). No relay experiment on level-indexed repair, independence of laboratory sources or permission to discard missing trials follows from these calculations.
