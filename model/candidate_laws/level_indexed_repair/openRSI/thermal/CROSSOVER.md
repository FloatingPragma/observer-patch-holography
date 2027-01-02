# How many levels fit a shorter observation interval?

**2a · [PC-008733](https://openrsi.foundation/openrsi-physics/commons/p/PC-008733/) · finite thermal comparison.** An observer can place n dates anywhere within an interval of length T. What is the smallest thermal system whose measured fluctuations have zero correlation at **all** nonzero differences of those dates? The [earlier result](https://github.com/OpenRSI-Foundation/physics-commons/issues/20804) holds the ratio $a=2\pi\beta\hbar/T$ fixed. Here the interval can shrink in thermal units. A factor of two in the required dimension emerges near $a=2\log n$.

Use the [same scalar experiment](VISIBILITY.md#the-two-limits). Subtract the mean, normalize the variance to one and require the centered Hermitian observable A to have $1/\Vert A\Vert ^2\ge v$ for a **fixed** $0<v<1$. Use a Gibbs preparation at $0<\beta<\infty$. Let $K_{jk}=\operatorname{Tr}\rho A(t_j)A(t_k)$, including the imaginary quadrature. We minimize Hilbert dimension d over the Hamiltonian, observable and placement of distinct dates. No bandwidth limit or minimum separation is imposed. Logarithms are natural.

## Results

For any fixed $\epsilon>0$, the following hold for large n. The error column permits $\Vert K-I\Vert_{F}^2\le b_n$ for any $b_n=o(n)$.

| Range of a | Minimum for exact $K=I$ | Minimum allowing error |
|---|---:|---:|
| $a\to\infty$, $a=o(\log n)$ | $\sim an/\log n$ | $\sim an/\log n$ |
| $(1+\epsilon)\log n\le a\le(2-\epsilon)\log n$ | $\sim n/2$ | $\sim n/2$ |
| $a\ge(2+\epsilon)\log n$ | $n+1$ | $\sim n$ |

For $a/\log n\to c$ with $2/3<c<3/4$, both minima are $\sim n/3$. Take $k=r=3$ below. The covering estimate uses $c>2/3$, and the construction uses $4c/3<1$.

Already at **177 dates and $v=1/2$ the minimum for exact agreement is 178 for every $a\ge28$**. The upper construction for the middle row uses two groups of dates. A prescribed grid can have a different cost. Every lower bound allows arbitrary dates. These are resource tests of a proposed description. They do not establish a thermal source, a clock calibration, a horizon area or quantum gravity on the repair law.

**At the transition.** The [sharp formula](CRITICAL.md) gives $d\sim5n/6$ for $v=1/2$ and $a=2\log n$. [Experimental resolution](RESOLUTION.md) changes the leading answer when the allowed sum of squared errors is comparable with $n/a^2$.

## A bound from covering frequencies

Set $u_j=t_j/T$ after a shift so $|u_j|\le1/2$. Measure energies from the ground in units $2\pi\hbar/T$, calling them $x_i$. The probability measure $\mu$ puts mass $e^{-a x_i}|A_{il}|^2/Z$ on each gap $x_l-x_i$, with $Z=\sum_i e^{-a x_i}$. Thus K is the Gram matrix of $e^{2\pi i u_j x}$ in $L^2(\mu)$. Mass starting above h is at most $d e^{-ah}/v$.

Suppose all but mass p is covered by M intervals of length at most $0<w<1/2$. Then

```math
(n-M)_{+}(1-4w^2)\ \le\ np+(1+4w^2)\sqrt{n b_n}. \tag{1}
```

**Proof.** Choose an orthonormal family of $(n-M)_{+}$ coefficient columns c for which

```math
f_c(y)=\sum_j c_j e^{2\pi i u_j y}
```

vanishes at every interval centre. For any covered x, $t\mapsto f_c(x+t)$ has a zero in $[-w/2,w/2]$. Split there. On either part the integral of the squared absolute value is at most $(2w/\pi)^2$ times that of the squared derivative. This is the interval Poincaré inequality after reflection at the free end. For this one-sided Wirtinger inequality see [Adcock, Gataric and Hansen, §3.2, (3.16)](https://arxiv.org/pdf/1411.0300#page=16) with $k=1$ and $c_1=2/\pi$.

Average over t, sum over c and integrate in x. For $K=I$ each c contributes one to the full squared norm and at most $\pi^2$ to the derivative norm, by multiplying its coefficients by the phases and by $2\pi i u_j$. The omitted mass costs at most np by Bessel's inequality at each point. For the allowed errors, the two full sums change by at most $\sqrt{nb_n}$ and $\pi^2\sqrt{nb_n}$, respectively. Indeed $\Vert K-I\Vert_{1}\le\sqrt{nb_n}$ in trace norm, and the coefficient projections conjugated by the multipliers have operator norms at most one and $\pi^2$. This proves (1).

For each destination l the gaps from origins up to h belong to $[x_l-h,x_l]$. Split each into k equal intervals. Whenever $a/\log n$ stays strictly above $2/k$ by a fixed margin, choose h strictly between $\log n/a$ and $k/2$ with fixed margins. For $d=O(n)$ the omitted mass tends to zero. Equation (1) gives

```math
d\ \ge\ n/k-o(n).
```

Larger d already satisfy this. Taking k equal to one and two gives the last two leading lower bounds.

## When the extra level is compulsory

Here $K=I$ exactly. Suppose $d\le n$. Choose $0<h<B$ and $\delta>0$ with $h+\delta<1/2$. Let q count all levels of energy at most B, with multiplicity. Put

```math
C=\lceil B/\delta\rceil,\quad
 L(q)=n(q e^{-ah}+n e^{-aB})/v,\qquad
 R=1-4(h+\delta)^2 .
```

The mass from origins above h times n is bounded by $L(q)$. Group the q low destinations into C bins of width at most $\delta$. Each bin requires just one interval of width $h+\delta$ to cover the retained gaps. All other destinations take at most $d-q$ more intervals. Hence

```math
(q-C)_{+} R\le L(q).
```

Suppose this rules out every $q>C$ and $L(C)<R$. Two destinations within $\delta$ would save one interval in the original cover with one per destination, contradicting (1). The ground is therefore unique. Write

```math
S=\sum_{i>0}e^{-a x_i}\le(C-1)e^{-a\delta}+n e^{-a B}.
```

Every frequency atom weighs at most $1/n$, by testing K on the normalized phase column at that frequency. Each transition into the ground from i costs at most $e^{-a x_i}/n$ in mass by reversing it. For the ground diagonal, centering and Cauchy–Schwarz give

```math
|A_{00}|^2/Z\le S\sum_{i>0} e^{-a x_i}|A_{ii}|^2/Z\le S/n
```

using the zero atom. Drop the ground as a destination. There are now at most $n-1$ intervals of width h. Consequently (1) requires

```math
1-4h^2\le L(C)+2S. \tag{2}
```

For $a\ge(2+\epsilon)\log n$ choose constant $1/(2+\epsilon)<h<1/2$, then $\delta$ small enough and $B=1$. The slope and intercept of L tend to zero. The grouping test excludes $q>C$, and the right side of (2) tends to zero. This rules out $d\le n$. A single ground with n excited levels suffices by the [one-row construction](VISIBILITY.md#the-finite-comparison-at-177-dates). Its squared norm tends to one.

**A finite instance.** At $n=177$, $v=1/2$ and $a\ge28$, take $h=0.35$, $\delta=0.11$, $B=0.55$. Then $C=5$, $L(6)<0.132<R=0.1536$, excluding every $q\ge6$ by linearity. Also $L(5)+2S<0.493<0.51$. The one-row construction has squared norm less than two. The [rational check](crossover.py) bounds the exponentials by finite sums.

## Put the dates in groups

Here is a construction for any fixed integer $r\ge2$. Suppose $a\to\infty$ and

```math
a(r-1)^2/r-\log n\longrightarrow-\infty .
```

We obtain $K=I$ with $d\sim n/r$ and visibility tending to one. At $r=2$ this proves the middle upper bound in the table.

Let $s=\lceil n/r\rceil$, choose an integer L with $L/a\to\infty$ and put $\kappa=r-1+(s-1)/(Ls)$. In units of T the $N=rs$ dates are

```math
u_{bj}=\frac{b+j/(Ls)}{\kappa},\qquad 0\le b<r,\quad 0\le j<s .
```

They span $[0,1]$. Drop any extra dates at the end. Use low energies $x_i=\kappa i/r$ with multiplicities $g_i=\lceil e^{a x_i}\rceil$ for $0\le i<r$. Take the s high energies

```math
y_l=\kappa\big(L(l+1/2)+(r-1)/(2r)\big),\qquad 0\le l<s .
```

The gaps $m=y_l-x_i$ pair under $(l,i)\mapsto(s-1-l,r-1-i)$ with sum $\Omega=\kappa Ls$. Every $\Omega u_{bj}$ is integral. Consequently the reverse of the complementary gap has exactly the desired phase on all dates. Give m forward mass

```math
p_m^+=\frac{1-e^{-a(\Omega-m)}}{N(1-e^{-a\Omega})}.
```

Combining with the complementary reverse mass gives $1/N$. The uniform Fourier sum vanishes on every nonzero date difference. If the j labels differ, sum over l first. Otherwise sum over i for the difference of the b labels. This fits both quadratures exactly.

The total number of low rows is $G=\sum g_i=o(s)$ by the assumed inequality and $a/L\to0$. The partition function satisfies $Z\to r$. Number low rows by $k=0,\ldots,G-1$. Use only the block below and its adjoint, with i the energy label of row k,

```math
M_{kl}=e^{2\pi i kl/s}\sqrt{\frac{Z p_m^+}{g_i e^{-a x_i}}}.
```

This supplies the chosen masses and gives zero mean. Replacing $1-e^{-a(\Omega-m)}$ by one gives orthogonal rows with squared norms at most $D=Z/[r(1-e^{-a\Omega})]\to1$. The squared Frobenius norm of the difference is at most

```math
\frac Ds\left(\sum_i g_i e^{-2a x_i}\right)
 \left(\sum_l e^{-2a(y_l-x_{r-1})}\right)
```

since $1-\sqrt{1-z}\le z$ and $\Omega-m=y_{s-1-l}-x_{r-1}+x_i$. Both sums stay bounded. Hence $\Vert A\Vert =\Vert M\Vert \to1$. The construction may use very high energies and very close dates.

**Finite example.** With $n=177$, $r=3$, $s=59$, $L=2$, $\kappa=147/59$ and $a=(118/49)\log2$, the same formulas use 21 low rows and 59 high destinations. Thus **80 levels suffice** at visibility above one half. The [reader](crossover.py) checks the paired weights, the Fourier sums, the norm bound and the loss of both geometric cancellations when a short lag is halved. The last control tests the uniform positive-frequency sum alone. At an altered lag the reverse phases need a fresh calculation.

## Test a proposed clock on the same readings

Keep the physical duration T between the first and last readings, the temperature, the dimension limit and the range certificate fixed. Change only how a candidate clock places the intermediate readings. Any subinterval of duration $T'>0$ containing m dates is another test with $a'=aT/T'$. Its squared error budget can be bounded by that of the full table. Equation (1) for $d\le d_0$, with one interval per destination, requires

```math
(m-d_0)_{+}(1-4h^2)
 \le m d_0 e^{-a'h}/v+(1+4h^2)\sqrt{m b_m},\qquad 0<h<1/2 .
```

**Two placements of the same 177 readings.** Use the 80-level example above, at the same T, $a=(118/49)\log2$, $v=1/2$ and $d_0=80$. Its placement fits the identity exactly. Any clock putting **89 dates in one twentieth of T** fails, even with error at most 0.003 in the **complex modulus** of every off-diagonal entry. Take $m=89$, $h=0.35$ and $b_m=89\cdot88\cdot0.003^2$. Then $a'h\ge(826/49)\log 2>16\log2$. For $T'=T/20$ the left side is 4.59 and the right side is about 3.85. A shorter interval only decreases the right side.

If the error can reach 0.003 **in each quadrature**, the squared error budget doubles. At $T'=T/20$ the right side becomes about 5.40, so $h=0.35$ is inconclusive. The same placement still fails at $h=0.30$. Now $a'h\ge(708/49)\log2>14\log2$, and the bound would require

```math
5.76 \le \frac{14240}{2^{14}}+1.36\cdot89\sqrt{176}\cdot0.003 < 5.69 .
```

Both tests need an independent upper bound on dimension. Without it the rejected placement may have a different fit.

**Equally spaced dates at the transition.** Suppose $a/\log n\to2$ and $b_n=o(n)$. A clock that assigns a vanishing fraction of dates to a shrinking neighborhood of at least one endpoint, in the sense below, requires $d\ge n-o(n)$. Remove the first $\alpha T$ for any fixed $0<\alpha<1$. If the remaining count m is a positive fraction of n, then $a'/\log m$ stays above two by a fixed margin. The last lower bound in the table applies to this subinterval and gives $d\ge m-o(n)$. The same holds removing the last $\alpha T$. Thus a saving of a fraction y of n requires at least that fraction of dates in **each** end interval for every fixed $\alpha>0$ in the limit. In particular, if at one end the upper limiting fraction tends to zero as $\alpha\downarrow0$, there is no leading saving. This includes equally spaced dates, where the one-row upper bound gives $d\sim n$. At $a=2\log n$ and $v=1/2$ this separates equal spacing from the freely placed $5n/6$ answer for exact zeros.

Both comparisons use a proposed conversion of an observer's dates to thermal units. An index in a signed book does not supply the conversion.

## Slowly increasing a

For completeness let $a\to\infty$, $a=o(\log n)$. Use the [integrated lower estimate](VISIBILITY.md#a-lower-bound-with-visibility) with $h=\log n/a\to\infty$. It suffices to treat $d=O(n/h)$, so the high-origin mass is $O(1/h)$. Choose the window integer k there tending to infinity with $k=o(h)$ and $k\sqrt R=o(1)$ for the discarded spectral fraction R in that estimate. This gives $d\ge(1-o(1))n/h$.

The [equally spaced construction](VISIBILITY.md#an-exact-construction-with-visibility-tending-to-one) still works with its original $r=\lfloor(\log n-2\log\log n)/a\rfloor\sim h$. In that construction $z=e^{-a(n-1)/(rs)}\to0$, $z^{-r}\le n/\log^2 n$, and the geometric sum estimates are uniform for $z\le1/2$. In particular $G=O(n/\log^2 n)=o(s)$ and $Z=r+O(1)$. The norm tends to one as before.

Run `python3 -IBS crossover.py` for the exact finite controls. The bounds leave other ratios of a to $\log n$ open.
