# How close to purity can one branch help?

**2a · [Physics Commons PC-91658](https://openrsi.foundation/openrsi-physics/commons/p/PC-091658/).** The observers measure successive qubits of one copy. Each can use the signs reported earlier on that copy to choose an equatorial axis. Their joint record distinguishes the coherent preparation from a diagonal input. For even $N$ and coherence $c$ write $h^2=N(1-c)/c$. How small can $h$ be before feedback loses its advantage over measuring $X$ throughout?

[Yaolong Shen](https://github.com/OpenRSI-Foundation/physics-commons/issues/17724) gives a counterexample to universal optimality at $h=1$, using one branch of a decision tree. [Denis Titov](https://github.com/OpenRSI-Foundation/physics-commons/issues/17822) studies the opposite, high noise, edge for all policies. Both submissions were awaiting review on 1 January 2027. This note uses [Shen's tree and Fourier comparison, §§2–4](https://github.com/Brandon3555-ops/pc91658-even-adaptive/blob/543126175bba90a88d0ec98e541ec86c17f8365b/proof.md). At the low noise edge one possible sum, displaced from zero on the first exit, changes the answer. We compute its contribution separately and optimize over the depth of the tree.

## Result

Under a diagonal input the signs are independent and fair. Write $R$ for the length of the sum of the signed unit directions and $S_j$ for the sum of $j$ fair signs. By [Sinan Bugu's walk representation](https://arxiv.org/abs/2612.37583), the likelihood ratio is $L=(h^2+R^2)/(N+h^2)$. The fixed measurement gives $R=|S_N|$. Compare policies by the Chernoff exponent $C=-\log\inf_{0<s<1}\mathbb E L^s$, using the same policy on independent copies. All logarithms are natural.

For a standard normal $Z$ let

$$
 A(s)=\mathbb E|Z|^{2s}=\frac{2^s\Gamma(s+1/2)}{\sqrt\pi},
 \qquad s_*=\arg\min_{0\le s\le1} A(s),
 \qquad \delta=\frac{1/2-s_*}{2}.
$$

Set

$$
 \beta_*^2=
 \frac{6\sqrt{2\pi}(1+2s_*)\,\zeta(1+2s_*)}
 {\pi^{1+2s_*}2^{1-s_*}\Gamma(2-s_*)},
 \qquad \lambda_*=\frac{\beta_*\log2}{2-2s_*}.
$$

Numerically $s_*\simeq0.433013$, $\delta\simeq0.033494$, $\beta_*\simeq2.121831$ and $\lambda_*\simeq1.296979$.

* For any $0<\lambda<\lambda_*$, all sufficiently large **even** $N$ and every $e^{-\lambda N^\delta}\le h\le1$, some depth of Shen's tree gives $C>C_X$.
* For any $\lambda>\lambda_*$, all sufficiently large even $N$ and every $0<h\le e^{-\lambda N^\delta}$, **every depth in the family below** gives $C<C_X$.

Thus if $b_N$ is the infimum of positive $h$ allowing strict improvement in this family, $\log(1/b_N)/N^\delta\to\lambda_*$. The first assertion bounds the width in $1-c$ of any interval of universal optimality adjoining purity by

$$
 \frac{\exp(-2\lambda N^\delta)}{N+\exp(-2\lambda N^\delta)} .
$$

[Qingyun Qian](https://github.com/OpenRSI-Foundation/physics-commons/issues/17407) gives such an interval for each fixed even $N$. [Denis Titov](https://github.com/OpenRSI-Foundation/physics-commons/issues/16775) covers the pure endpoint. The second assertion leaves other feedback policies open. We make no claim about the borderline $\lambda=\lambda_*$ or the first size where improvement occurs. The supplied preparation and instrument are external to the repair law.

## A family of finite measurements

Put $m=N-2$, choose integer $6\le\ell\le m$, and set

$$
 q=\ell+1,\qquad a=8q\,2^{-\ell},\qquad u=\sqrt{1+a}-1 .
$$

The lower cutoff keeps $0<a<1$. Use the real axis twice. If the signs disagree, keep that axis. If they agree, start at radius two. At resultant $v$ of length $r>0$, choose the direction $(v/r)(p+i\sqrt{1-p^2})$. The positive sign continues the branch and the negative sign exits. At any exit, keep the line of the resultant for all remaining measurements.

Initially use $p=1-a/4$. The negative sign exits at radius $1+u$, and the positive sign gives squared radius $9-a$. After $j$ positive signs on the branch, $1\le j\le\ell-1$, put

$$
 k=2+j,\qquad d=2^{j-1}a,\qquad r^2=k^2-d,\qquad p=\frac{2k-d}{2r}.
$$

The negative sign exits at radius $k-1$. The positive sign gives squared radius $(k+1)^2-2d$, and exits too if $j=\ell-1$. At that last choice $d=2q=2k$, so the final positive exit has radius $q-1$. Going backwards halves $d$ at each step. Thus $0<d\le2k\le4(k-1)$, giving $r>0$ and $0\le p\le1$.

For $0<h\le1$ put $f(x)=(h^2+x^2)^s$ and $F_j(x)=\mathbb E f(x+S_j)$. A straight continuation from radius $x$ costs $F_j(x)$ before normalization. In the straight comparison tree call the outward sign positive along the branch, a predictable relabeling of fair signs. Only the first negative exit and the last positive exit change their radii. Conditional on initial agreement the change in expected cost is

$$
 \Delta=\tfrac12[F_{m-1}(1+u)-F_{m-1}(1)]
       -2^{-\ell}[F_{m-\ell}(q+1)-F_{m-\ell}(q-1)] .
$$

The unconditional difference in likelihood moments is $\Delta/[2(N+h^2)^s]$.

## Where to evaluate the moments

The minimizer $s_*$ lies in $(3/8,1/2)$. Indeed $A$ is strictly convex and $(\log A)'(s)=\log2+\psi(1/2+s)$ with $\psi$ the digamma function. At $1/2$ the derivative of $\log A$ is $\log2-\gamma>0$ with $\gamma$ Euler's constant. At $3/8$ it is at most $\log2-\gamma-1/7<0$ by the first term of $\psi(1)-\psi(1-d)=\sum_{k\ge1}d/[k(k-d)]$ with $d=1/8$. For example $0.56<\gamma<0.60$ follows by bounding it between $H_{32}-\log33$ and $H_{32}-\log32$, with $H_j$ the harmonic sum.

Fix $I=[3/8,s_+]$ with $s_*<s_+<1/2$. The fixed likelihood moment differs from $A(s)$ by $O(N^{-3/16})$ on $I$, uniformly for $0<h\le1$. To see this, dropping $h^2$ in the numerator and denominator costs $O(N^{-3/8})$ by concavity and $\mathbb E S_N^2=N$. Smooth $|x|^{2s}$ to $(\rho+x^2)^s$ with $\rho=N^{-1/2}$ at cost at most $\rho^{3/8}$. The fourth derivative is bounded by $C\rho^{3/8-2}$ by scaling $x$ by $\sqrt\rho$. Replace the $N$ signs in $S_N/\sqrt N$ one at a time by independent standard normals with the same scaling. The Taylor terms through order three cancel by matching moments. The total remainder is $O(N^{-1}\rho^{3/8-2})$ by the fourth moments. Removing the smoothing on the Gaussian side gives the estimate.

For every depth the adaptive moment differs from the fixed one by $O(N^{-3/8})$ on $I$. In the expression for $\Delta$ use $|f(x)-f(y)|\le |x-y|^{2s}$ from the triangle inequality for $(h,x)$ and concavity. Both moments are convex in $s$. At the endpoints of $I$ both eventually exceed their values at $s_*$ by a fixed gap, so the infima are attained inside $I$. Since $A''$ is positive and continuous there, either optimizer satisfies

$$
 |s-s_*|=O(N^{-3/32}).
$$

In particular $(s-s_*)\log N\to0$. In what follows $s$ may be either optimizer, and estimates are uniform for this range.

## The binomial atom at zero

Write

$$
 T_m=F'_{m-1}(1),\qquad
 G_m=\frac{F_{m-\ell}(q+1)-F_{m-\ell}(q-1)}{2q},\qquad
 p_m=\Pr(S_{m-1}=-1)\sim\sqrt{2/(\pi m)} .
$$

Since $m$ is even, $1+S_{m-1}$ is even. At zero keep the entire finite change. On the other records, the total second derivative along the displacement is $O(m^{-1/2})$. Indeed the largest binomial atom is $O(m^{-1/2})$ by Stirling's formula, and $|f''(2k+t)|\le C|k|^{2s_+-2}$ for $k\ne0$ and $0\le t\le u<1$. The majorant is summable. Since $f'(0)=0$, Taylor expansion gives

$$
 \frac{4m^{3/2}}a\Delta =
 m^{3/2}(T_m-G_m)+P+O(m a+m^{3/2}a|T_m|),
 \qquad
 P=\frac{2m^{3/2}p_m}{a}\big[(h^2+u^2)^s-h^{2s}\big].
 \tag{1}
$$

Here $2u/a=1+O(a)$ and $2q\,2^{-\ell}=a/4$. The derivative of $z^s$ decreases. Integrating it between $h^2$ and $h^2+u^2$ and using $u\asymp a$ gives constants $c_0,C_0>0$ with

$$
 c_0 m a\max(h,a)^{2s-2}\le P\le C_0 m a h^{2s-2}. \tag{2}
$$

## The derivative and finite difference

For $0<h\le1$ the Gaussian integral gives

$$
 f(x)-h^{2s}=\int_0^\infty(1-\cos tx)w_{s,h}(t)\,dt,
 \qquad
 w_{s,h}(t)=\frac{s}{\sqrt\pi\,\Gamma(1-s)}
 \int_0^\infty v^{-s-3/2}e^{-h^2v-t^2/(4v)}\,dv .
$$

Indeed use $z^s=s\int_0^\infty(1-e^{-vz})v^{-s-1}\,dv/\Gamma(1-s)$ and the cosine transform of a Gaussian. For $t>0$ put

$$
 D_s=\frac{4^{s+1/2}\Gamma(s+1/2)s}{\sqrt\pi\,\Gamma(1-s)}.
$$

Substituting $t^2/(4v)$ for $v$ at $h=0$ gives $w_{s,0}(t)=D_st^{-1-2s}$. Dropping $e^{-h^2v}$ in the integral for the weight and its negative derivative gives

$$
 0<w_{s,h}(t)\le D_st^{-1-2s},\qquad
 0<-w'_{s,h}(t)\le(1+2s)D_st^{-2-2s}.
$$

The prime means differentiation in $t$. Both functions are continuous in $(s,h,t)$ up to $h=0$ for $t>0$ by domination. For each $h>0$ the tail decays exponentially, by reserving half the exponent and using $h^2v+t^2/(4v)\ge ht$. Thus we may differentiate the moment integral at each positive $h$.

The characteristic function of $S_j$ is $\cos^j t$. Consequently $T_m-G_m$ is the integral against $w_{s,h}(t)\,dt$ of

$$
 t\sin t\cos^{m-1}t-\frac{\sin(qt)}{q}\sin t\cos^{m-\ell} t.
$$

Write $t=j\pi+x$, $|x|\le\pi/2$ and $j\ge0$, retaining only $x\ge0$ at $j=0$. Since $m$ is even and $q=\ell+1$, the integrand before weighting is

$$
 j\pi\sin x\cos^{m-1}x + B(x),\quad
 B(x)=\sin x\cos^{m-\ell}x
 \left[x\cos^{\ell-1}x-\frac{\sin(qx)}q\right].
$$

### The odd term

Define the continuous positive function on $[0,1]$

$$
 K(h)=\sqrt{2\pi}\sum_{j\ge1}j\pi[-w'_{s_*,h}(j\pi)].
$$

The odd term, integrated and multiplied by $m^{3/2}$, equals $-K(h)+o(1)$. Pair $x$ with $-x$ and put $y=\sqrt m\,x$ for $x>0$. The weight difference divided by $2x$ tends to $w'_{s_*,h}(j\pi)$ along any sequence where $h$ converges to that argument's limiting value. The resulting integrand after scaling is dominated by $C j^{-1-2(3/8)}y^2e^{-y^2/4}$ from the derivative bound and $\cos x\le e^{-x^2/2}$. Since $2\int_0^\infty y^2e^{-y^2/2}\,dy=\sqrt{2\pi}$, dominated convergence proves the claim along each convergent subsequence of noise values, hence uniformly. In particular

$$
 K(0)=\sqrt{2\pi}\,D_{s_*}(1+2s_*)\pi^{-1-2s_*}\zeta(1+2s_*).
$$

### Depths with $q=o(\sqrt m)$

For $|x|\le\pi/2$ we have $|B(x)|\le C q^2 x^4 e^{-m x^2/4}$ for large $m$. Use $1-\cos^{\ell-1}x\le(\ell-1)x^2/2$ and $|qx-\sin(qx)|\le |qx|^3/6$. The total contribution from $j\ge1$ after multiplying by $m^{3/2}$ is $O(q^2/m)$ by summability of the weight away from zero.

At $j=0$, $m^{2-s}/q^2$ times the integral of $B$ against the weight is bounded. If in addition $q\to\infty$, it tends to

$$
 J=\frac{D_{s_*}}6\int_0^\infty y^{3-2s_*} e^{-y^2/2}\,dy
   =\frac{D_{s_*}2^{1-s_*}\Gamma(2-s_*)}{6}.
$$

Indeed $m^2 B(y/\sqrt m)/q^2\to y^4 e^{-y^2/2}/6$ by Taylor expansion, since $(\ell-1)/q^2\to0$. Also $m^{-1/2-s}w_{s,h}(y/\sqrt m)=w_{s,h/\sqrt m}(y)\to D_{s_*}y^{-1-2s_*}$ by scaling in the integral. A majorant is $C(y^{3-2s_+}+y^{3-2(3/8)})e^{-y^2/4}$. We conclude, for $q\to\infty$, $q=o(\sqrt m)$,

$$
 m^{3/2}(T_m-G_m)=-K(h)+o(1)+(J+o(1))q^2 m^{s-1/2}. \tag{3}
$$

The coefficient $\beta_*$ in the result is $\sqrt{K(0)/J}$.

### Larger depths

We also need an estimate without a small depth assumption. For $T_m$ alone the even term in each interval is $x\sin x\cos^{m-1}x$, and the odd term is unchanged. The even terms for $j\ge1$ are $O(m^{-3/2})$ after integration. At $j=0$ the same change of variable gives

$$
 m^{1-s}T_m\longrightarrow
 D_{s_*}\int_0^\infty y^{1-2s_*}e^{-y^2/2}\,dy>0. \tag{4}
$$

The error term in (1) is therefore $O(m a)$. If $q/\sqrt m\to b\in(0,\infty)$, then $m^{1-s}(T_m-G_m)$ tends to

$$
 D_{s_*}\int_0^\infty y^{1-2s_*} e^{-y^2/2}
 \left(1-\frac{\sin(by)}{by}\right)dy>0.
$$

For this limit use $|B(x)|\le2x^2e^{-mx^2/4}$ for large $m$, since $\ell=O(\sqrt m)$. The contributions outside the central interval are $O(m^{-3/2})$ before scaling, including the paired odd term. The central integrals in both limits admit the majorant $C(y^{1-2s_+}+y^{1-2(3/8)})e^{-y^2/4}$.

If $q/\sqrt m\to\infty$, then $m^{1-s}G_m\to0$. Indeed

$$
 |f(x+1)-f(x-1)|\le C(1+|x|)^{2s-1}
$$

by boundedness for $|x|\le2$ and the mean value theorem otherwise. For $\ell\le m/2$, the largest atom of $x=q+S_{m-\ell}$ is $O(m^{-1/2})$. Sum the bound over $|x|\le\sqrt m$ with this maximum mass, and use its boundary value outside to get expectation $O(m^{s-1/2})$. Division by $2q$ suffices. For $\ell>m/2$ the uniform bound gives $G_m=O(m^{-1})$. This proves the positive gap on the scale in (4) for both ranges of large depths.

## Choosing the depth

For fixed $\beta>0$ take $\ell=\lceil\beta N^\delta\rceil$. Then

$$
 q^2m^{s-1/2}\to\beta^2,\qquad
 \log a=-(\beta\log2+o(1))N^\delta
$$

by the optimizer estimate. Let $0<\lambda<\lambda_*$ and choose

$$
 (2-2s_*)\lambda/\log2<\beta<\beta_* .
$$

For $h\ge e^{-\lambda N^\delta}$ the upper bound (2) makes $P=o(1)$ uniformly. Since $J\beta^2<K(0)$, choose $\varepsilon>0$ so $K(h)-J\beta^2$ is bounded below by a positive constant on $[0,\varepsilon]$. Equations (1) and (3) give $\Delta<0$ throughout the required part of that interval. On $[\varepsilon,1]$ choose a second, fixed $\beta'>0$ small enough that $J(\beta')^2<\min_{[\varepsilon,1]}K$. The upper bound in (2) is again $o(1)$ since $h$ is bounded below. This gives $\Delta<0$ there too. Evaluation at the fixed optimizer proves $C>C_X$.

At $h=e^{-\lambda N^\delta}$ the size of the improvement at the first depth is

$$
 C-C_X\sim\frac{[K(0)-J\beta^2]a}{8A(s_*)m^{3/2}N^{s_*}} .
$$

Indeed the difference of the two minimum moments lies between the moment differences evaluated at the two optimizers. Both have the same leading term by (1)–(3), and both minimum moments tend to $A(s_*)$.

## Why another depth cannot keep this family ahead closer to purity

Fix $\lambda>\lambda_*$ and take any sequence $0<h\le e^{-\lambda N^\delta}$. Evaluate at the adaptive optimizer. If $\Delta>0$, its minimum moment exceeds the fixed minimum, hence $C<C_X$. We show eventual positivity by ruling out any subsequence with $\Delta\le0$. Take further subsequences so the depth ratios below converge in $[0,\infty]$.

If $q/\sqrt m$ has positive limit, possibly infinite, (4) and the large depth estimates give a positive gap in $T_m-G_m$ of order $m^{s-1}$. Since $P\ge0$ and $a$ is exponentially small in $\ell$ up to the factor $8q$, (1) is positive.

Suppose $q=o(\sqrt m)$ and $\ell\to\infty$. Let $\beta$ be the limit of $\ell/N^\delta$. For $\beta>\beta_*$, including $\beta=\infty$, (3) gives a strictly positive lower bound on $m^{3/2}(T_m-G_m)$ and $ma\to0$. For $\beta\le\beta_*$ the right side of (3) is bounded. Here $P/(ma)\to\infty$ by (2), since $h,a\to0$. In fact $P\to\infty$. If $h\le a$, (2) gives $P\ge c_0 m a^{2s-1}\ge c_0 m$. If $h>a$, it gives

$$
 \log P\ge \big[(2-2s_*)\lambda-\beta\log2+o(1)\big]N^\delta,
$$

whose leading coefficient is strictly positive. This proves the sign even for depths growing very slowly.

Finally take a constant depth on a subsequence. Then $0<u<1$ is fixed. Set $\alpha=2s_*<1$. For the first exit,

$$
 \frac{F_{m-1}(1+u)-F_{m-1}(1)}{p_m}
 \longrightarrow
 V(u)=u^\alpha+\sum_{k\ge1}
 \left[(2k+u)^\alpha+(2k-u)^\alpha-2(2k)^\alpha\right].
$$

Indeed first subtract $uT_m$ from the numerator. Its ratio to $p_m$ vanishes by (4). For the remaining sum, each fixed even position has probability divided by $p_m$ tending to one, and all these ratios are at most one. The second derivative bound used in (1) dominates the remainders away from zero. The zero term converges to $u^\alpha$ and linear terms cancel when the limiting positions are paired.

The series is continuous on $[0,2]$ by the summable tail bound $O(k^{\alpha-2})$. It is strictly concave there and vanishes at both endpoints. At $2$ the partial sum through $k=M$ is $(2M+2)^\alpha-(2M)^\alpha\to0$. Thus $V(u)>0$. At the final exit $G_m=O(m^{s-1})=o(p_m)$ by (4) and the bounded $q$ estimates for $B$. This proves $\Delta>0$ in the last case, completing the depth comparison.

## Finite check

Run `python3 -IBS edge.py`. The [script](edge.py) compares the complete squared-radius probability difference obtained by following the tree with the two changed exits in the formula for $\Delta$. It uses rational arithmetic for the masses and for both coefficients of each quadratic irrational. Four finite sizes check the identity and the displaced atom at zero. The displayed constants are floating point estimates. The large size conclusions follow from the proof.
