# Four equatorial measurements and the last three choices

**2a · [Physics Commons PC-91658](https://openrsi.foundation/openrsi-physics/commons/p/PC-091658/) · Partial theorem.** Four observers each measure one qubit of the same copy. Each may choose a phase using every earlier sign on that copy. For **four qubits at every coherence** this freedom cannot improve the Chernoff exponent over measuring Pauli $X$ throughout. The comparison holds for every exponent parameter separately. For **any even number** of qubits it also holds when the first $N-3$ measurements keep the walk straight, with arbitrary feedback on the final three. The first measurement always meets this condition. A separate result covers a single intermediate sign report at any time under the symmetry below.

The quantum preparation and readout are those of the question. This is a mathematical result for that supplied apparatus. The [walk representation](https://arxiv.org/abs/2612.37583) is due to Sinan Bugu. [Denis Titov](https://github.com/OpenRSI-Foundation/physics-commons/issues/16775) covers every even size at the pure endpoint and a large noise range. [Qingyun Qian](https://github.com/OpenRSI-Foundation/physics-commons/issues/17407) covers a neighborhood of the pure endpoint at each fixed even size. The argument below uses an exact two-step optimization for a logarithmic payoff. Earlier feedback can change the answer. [Yaolong Shen](https://github.com/OpenRSI-Foundation/physics-commons/issues/17724) gives a counterexample to universal optimality. [The low noise edge](EDGE.md) gives a sharp asymptotic boundary for that family of policies. The optimal policy at each finite size remains to be determined.

## Reduce the comparison to logarithms

At zero coherence the two distributions agree. Under any diagonal input, the reported signs $\epsilon_j$ are independent and fair. The phase $\phi_j$ is chosen before seeing sign $j$. In record order let $R$ be the final length of the walk with increments $\epsilon_j e^{-i\phi_j}$. A straight step lies along the current sum, in either direction. At zero any direction works. A straight policy gives $R$ the law of $|S_N|$, where $S_N$ is the sum of independent fair signs.

For coherence $0<c\le1$ the likelihood ratio is $L=1-c+cR^2/N$. We prove

$$
 \mathbb E\log(a+R^2)\ \ge\ \mathbb E\log(a+S_N^2)
 \quad\text{for every }a>0 .
$$

For $0<s<1$ and $x\ge0$,

$$
 x^s=\frac{s\sin(\pi s)}{\pi}\int_0^\infty
 b^{s-1}\log(1+x/b)\,db .
$$

Substitution and integration by parts give the identity by the beta integral. Equivalently divide the integral by its finite positive value at $x=1$. Apply this to $x=L$ with $a=N(1-c+b)/c$ in the log comparison. The additive constant cancels and the integrands are nonnegative. Thus $\mathbb E L^s$ is at least its straight value. Taking infima over the open interval and then negative logarithms gives the claim including endpoint limits.

## One intermediate sign record at any time

A separate all-size result describes the information a useful feedback policy must use. Pick unit vectors $u_j$ for the measurement axes, absorbing any predictable reversal into the sign $\eta_j$. The resulting signs remain independent and fair under the diagonal input since each reversal is chosen before the sign. Let $G_{ij}=u_i\cdot u_j$ record the inner products of the chosen directions and let $Q_{ij}=\eta_i\eta_j$ record all relative signs. Then $R^2=\sum_{ij}G_{ij}Q_{ij}$.

**If $G$ and $Q$ are independent under the diagonal input, the comparison holds for every even size.** For example, fix a time after any number of readings. Take a single binary report of the earlier signs which changes sign when they are all reversed, such as the last reading or the majority of an odd number of signs. Allow this report to select either of two arbitrary lists of remaining axes. Hold the earlier axes fixed. Predictable reversals of any axis are allowed if the report uses the signs after absorbing those reversals. Each complete relative-sign record has exactly two equally likely sign representatives, and the report takes opposite values on them. The report is therefore independent of $Q$. This includes every predetermined list and any list chosen after seeing the first sign.

For the proof, condition on $G$. The squared length has the same distribution as that from any fixed vectors with this Gram matrix and independent fair signs. For a standard two-dimensional Gaussian $Z$ and $t>0$ the characteristic function and Hölder's inequality give

$$
 \mathbb E[e^{-tR^2}\mid G]
 = \mathbb E_Z\prod_{i=1}^N\cos(\sqrt{2t}\,Z\cdot u_i)
 \le\prod_{i=1}^N
    \left(\mathbb E_Z|\cos(\sqrt{2t}\,Z\cdot u_i)|^N\right)^{1/N}
 =\mathbb E e^{-t S_N^2}.
$$

The last equality uses rotational symmetry and even $N$. Equality requires all absolute cosines equal almost everywhere by equality in Hölder and their identical norms. Continuity extends this to every $Z$. The second derivatives at zero give the same $u_i u_i^\mathsf{T}$ for each axis. Thus a nonparallel pair makes the conditional inequality strict. Average over $G$ and integrate against $e^{-at}\,dt/t$ after subtracting each side from one to prove the logarithmic comparison. Here $\int_0^\infty e^{-at}(1-e^{-xt})\,dt/t=\log(1+x/a)$ by integration in $x$. Dependence between $G$ and $Q$ can prevent the factorization.

## Optimize two remaining readings

At squared length $x$ the two children have squared lengths $x+1\pm2\sqrt{x}\,u$ for a freely chosen $0\le u\le1$. This holds conditionally on the entire record. A last step minimizes the mean logarithm at $u=1$ by concavity. Its value is

$$
 g_1(x)=\tfrac12\log[(a+x-1)^2+4a].
$$

With two steps left put $r=a+x$ and $v=4xu^2$. Four times the optimal value $g(x)$ is the logarithm of the minimum over $0\le v\le 4x$ of

$$
 [(r+\sqrt v)^2+4a][(r-\sqrt v)^2+4a]
 =(v-r^2+4a)^2+16ar^2.
$$

The minimizing $v$ is $r^2-4a$ clipped to the allowed interval. Since $r^2-4a-4x=r(r-4)$, this gives the following formulas. The first two rows apply only when $a\le4$. At shared endpoints both formulas agree.

| Range | $\exp(4g(x))$ | $g'(x)$ |
|---|---|---|
| $r\le2\sqrt a$ | $(r^2+4a)^2$ | $r/(r^2+4a)$ |
| $2\sqrt a\le r\le4$ | $16ar^2$ | $1/(2r)$ |
| $r\ge4$ | $r^2[(r-4)^2+16a]$ | $1/(2r)+(r-4)/(2[(r-4)^2+16a])$ |

At any even integer length the straight choice attains this minimum. At zero there is no choice, and for positive even lengths $x\ge4$. At other lengths straight continuation can fail. At $x=a=1$, for example, the minimizer has $v=0$ while straight gives $v=4$.

## An odd integer length with three choices left

Let the length be an odd positive integer $j$. The next two possible squared lengths $x\le y$ satisfy $x+y=2(j^2+1)$ with $(j-1)^2\le x\le j^2+1$. We show $g'(x)\ge g'(y)$. This makes $g(x)+g(y)$ smallest at the left endpoint, where both children have even integer lengths. Consequently straight steps throughout attain the minimum.

**When $j=1$**, write $r=a+x$ and $s=a+y$ with $0\le x\le2$ and $y=4-x$. For $a\ge2$ the derivative in the third row is decreasing. Indeed, with $z=r-4\ge0$, its derivative has sign opposite to

$$
 (z^2+16a)^2-(16a-z^2)(z+4)^2
 =2z^4+8z^3+16z^2+16a(z-4)^2+256a(a-2)\ge0 .
$$

Hence the second and third rows together are decreasing for $a\ge2$. The larger argument $s$ always exceeds $2\sqrt a$ since $s\ge a+2$. If $r$ lies in the first row, $g'(x)\ge1/(a+4)$ by monotonicity there. This dominates $1/(2s)$ in the second row. In the third row it dominates $1/8$ for $2\le a\le4$. For $a<2$ and $s\ge4$ use $s-4=a-x\le a$ to get $g'(y)\le1/8+1/32<1/(a+4)$.

It remains to compare the second row at $r$ with the third at $s$ for $a<2$. Put $z=s-4=a-x\ge0$. Then $s-r=4-2x\ge2z$ and $rs\le2a(4+a)\le12a$. Thus

$$
 \frac1r-\frac1s\ge\frac{2z}{12a}\ge\frac{z}{z^2+16a}.
$$

**When $j\ge3$**, both arguments lie in the third row. For $j\ge5$ the second term there decreases because $a+x-4\ge a+12\ge4\sqrt a$. For $j=3$ we have $x+y=20$. If $5\le x\le10$, the two positive numbers $z=a+x-4\le w=a+y-4$ satisfy

$$
 zw\ge(a+1)(a+11)>16a,
$$

since $a^2-4a+11>0$. Cross multiplication gives $z/(z^2+16a)\ge w/(w^2+16a)$. If $4\le x\le5$, then $y\ge15$ and $a\le z\le a+1$. For $a\ge2$ use the decreasing derivative proved above. For $0<a<2$, the convex function $z+16a/z$ on this interval is at most $a+16$ by checking both endpoints. Hence

$$
 2g'(x)\ge\frac1{a+5}+\frac1{a+16}>
 \frac1{a+15}+\frac1{a+11}\ge 2g'(y).
$$

This exhausts the possibilities. With $N$ even and the first $N-3$ steps straight, the conditioning length is an odd integer with the same distribution as $|S_{N-3}|$. Averaging the conditional comparison proves the logarithmic inequality.

The [rational checks](geo.py) compare all three branches to direct products, test a case where straight continuation loses and check the derivative comparisons on a finite mesh. Run `python3 -IBS geo.py`. The proof above covers every real phase and positive floor.
