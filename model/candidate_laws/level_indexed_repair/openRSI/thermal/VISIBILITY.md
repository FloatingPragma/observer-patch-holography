# What changes when an observer can resolve the thermal fluctuations?

**2a · One scalar correlation on a finite interval.** Suppose a laboratory measures both quadratures of a [thermal autocorrelation](README.md) at all differences of 177 dates. Every nonzero difference gives zero. At $2\pi\beta\hbar/T=900$ the least dimension is **20**. If the observer can also certify that the thermal variance is at least half the square of the largest absolute reading of the centered observable, the least dimension is **178**. Both minima optimize over the choice of dates in an interval of length $T$. The lower bounds hold for every placement.

These are two tests of a proposed thermal description for [PC-008733](https://openrsi.foundation/openrsi-physics/commons/p/PC-008733/). The [177 answers inside 40's interval](../phase_marks/ENCLOSED.md) motivate the sample count. Those records do not supply a Gibbs preparation, a temperature, zero thermal correlations or a bound on the observable's range.

## The two limits

Take a finite Hamiltonian $H$, $\rho=e^{-\beta H}/Z$ with $\beta>0$, and one Hermitian $A$ with $\operatorname{Tr}(\rho A)=0$, $\operatorname{Tr}(\rho A^2)=1$. The visibility here is $v=1/\|A\|^2$, using the operator norm. Before normalization this is variance divided by the squared norm of the centered observable. A lower bound on $v$ needs an upper bound on its full range, even on outcomes too rare to appear in a finite run.

Write $C(t)=\operatorname{Tr}(\rho A(t)A)$ with $A(t)=e^{iHt/\hbar}Ae^{-iHt/\hbar}$. For $n$ dates $t_j$ in an interval of length $T$, take $K_{jk}=C(t_j-t_k)$. Fix $a=2\pi\beta\hbar/T>0$ and let $n$ grow. For $K=I$ the minimum dimension, optimizing also over dates, satisfies

| Observation required | Minimum dimension |
|---|---:|
| Normalized correlation alone | $(1+o(1))\sqrt{2n}$ |
| Also $v\ge v_0$ for any fixed $0<v_0<1$ | $(1+o(1))a n/\log n$ |

Logarithms are natural. Both equivalents still hold if exact zeros are relaxed to any budget $\sum_{j\ne k}|K_{jk}|^2\le b_n$ with $0\le b_n=o(n)$. For example, a uniform off-diagonal tolerance $o(n^{-1/2})$ suffices. All lower bounds allow arbitrary dates. All upper bounds use equally spaced dates and exact zeros, with one Hamiltonian and one observable per experiment. No fixed bandwidth or upper bound on energy is imposed.

[Qingyun Qian, PCR-19243](https://github.com/OpenRSI-Foundation/physics-commons/issues/19243) bounds the number of gaps using finitely many lag samples and gives a thermal simulator for approximate scalar correlations on an entire window. We use the gap count argument and impose detailed balance on the lower bound. Our construction prescribes only the sampled zeros. It leaves the values between them free.

## A lower bound without visibility

Shift the ground energy to zero. Write $x_i=E_iT/(2\pi\hbar)$, so $\rho_i=e^{-a x_i}/Z$. Each ordered pair contributes mass $\rho_i|A_{ij}|^2$ at $x=x_j-x_i$ to a probability measure $\mu$. For every $x>0$, $p_{-x}=e^{-a x}p_x$ where $p_x=\mu(\{x\})$. With $u_j=t_j/T$ measured from the start of the interval and $w(x)_j=e^{-2\pi i u_j x}$,

$$
 K=\int w(x)w(x)^*\,d\mu(x),\qquad
 F(y)=\left|n^{-1}\sum_j e^{2\pi i u_j y}\right|^2 .
$$

For exact zeros the [positive gap bound](README.md) gives $d(d-1)/2\ge n-1$. Indeed split $K=P_0+P_++P_-$ by sign of $x$. The positive matrix $P_+-\overline{P_-}$ has the same range as $P_+$ by strict detailed balance. It is real when $K=I$, since its imaginary part equals that of $K$. Its range therefore contains the range of $P_-$ as well. Only the constant vector can be missing. Each positive gap needs a distinct unordered pair of levels.

For robustness put $B=n^2/\|K\|_F^2$, with Frobenius norm. Expanding the trace square gives

$$
 \sum_x p_x^2\ \le\ \iint F(x-y)\,d\mu(x)d\mu(y)=1/B.
$$

Moreover $\int F(x-y)d\mu(x)=w(y)^*K w(y)/n^2\le 1/\sqrt B$. For $|x-y|\le1/4$, the phases lie on an arc of length at most $\pi/2$, hence $F(x-y)\ge 1/2$. Any interval of length $1/2$ has mass at most $2/\sqrt B$. Tile $[0,\infty)$ with these intervals and use detailed balance, counting the atom at zero once. Then

$$
 \mu((-\infty,0])\le\frac{2}{(1-e^{-a/2})\sqrt B},\qquad
 \frac{d(d-1)}2\ge B\,\mu((0,\infty))^2
$$

by Cauchy–Schwarz. The error budget gives $B\sim n$.

## An exact sparse construction

Use dates $0,\Delta,\ldots,(n-1)\Delta$ with $\Delta=T/(n-1)$. For an integer $N\ge n$, measure energies in units $2\pi\hbar/(N\Delta)$. Suppose the positive differences of integer energies cover every nonzero residue modulo $N$. For each such residue $r$ select one upward transition with that residue and denote its Boltzmann ratio by $b_r=e^{-\beta(E_{\rm high}-E_{\rm low})}$. Give this transition mass

$$
 p_r^+=\frac{1-b_{N-r}}{N(1-b_r b_{N-r})}.
$$

The reverse mass is $b_r p_r^+$. Total mass in residue $r$ is $p_r^++b_{N-r}p_{N-r}^+=1/N$, including the self-opposite residue when $N$ is even. Set the squared modulus of each chosen matrix element to $p_r^+/\rho_{\rm low}$ and impose Hermitian symmetry. Choose real diagonal entries of Gibbs mean zero and variance $1/N$ by centering and scaling a nonconstant diagonal. All other entries vanish. Each residue now has mass $1/N$, giving $K=I$ by the finite Fourier sum. The observable may have very large norm.

Here is how to order the levels so the **upward** gaps suffice. For any prime power $q$ put $m=q^2+q+1$. Take a [Singer difference set](https://doi.org/10.1090/S0002-9947-1938-1501951-4) $D$ with $q+1$ elements in $\mathbb Z_m$ and $D-D=\mathbb Z_m$. To see existence, identify the cyclic quotient $\mathbb F_{q^3}^{\times}/\mathbb F_q^{\times}$ with $\mathbb Z_m$. The lines in a two-dimensional $\mathbb F_q$-plane $U$ give $D$. For each nonzero $h$ the planes $U$ and $hU$ intersect in a nonzero vector. Thus $h$ is a ratio of two nonzero elements of $U$.

Write $D=\{a_1,\dots,a_{q+1}\}$. For $N=2m$ use the following list of residues, lifting successively to strictly increasing integer energies by adding multiples of $N$.

$$
 2a_1,\dots,2a_{q+1},\quad 2a_{q+1}+1,\dots,2a_1+1 .
$$

Within the two blocks opposite orders give every nonzero even difference. From the first block to the second all odd differences occur. Choose the first prime $q\ge\sqrt{n/2}$. By the prime number theorem $q\sim\sqrt{n/2}$, so the $2(q+1)$ levels suffice for the first limit.

For $n=177$, take $q=9$, $N=182$ and
$D=\{0,8,11,24,28,33,34,70,72,84\}$. This uses 20 levels. At 19 the positive gap count is at most 171, below 176. The same minimum applies to every $173\le n\le182$ at every positive temperature.

## A lower bound with visibility

For any $h>0$, the total mass from initial levels with $x_i>h$ is at most $d e^{-ah}/v_0$, since $\sum_j|A_{ij}|^2\le1/v_0$ and $Z\ge1$. For the remaining transitions each final level $j$ gives an interval $[x_j-h,x_j]$. Denote their union by $U$.

For integer $k\ge1$, [the Fourier window bound](../phase_marks/MANY.md#a-lower-bound-on-the-part-near-zero) gives $\int_{-k}^k F\ge\phi(k)=k/(k+9/10)$. For $K=I$, integrate $\int F(x-y)d\mu(x)=1/n$ over $y$ in $U+[-k,k]$. Each $x\in U$ contributes at least $\phi(k)$. Thus

$$
 1\le \frac{d e^{-ah}}{v_0}+\frac{d(h+2k)}{n\phi(k)} .
$$

With $h=(\log n)/a$ and $k=\lceil\sqrt h\rceil$, this proves the second lower bound.

For the allowed errors let $P$ project onto eigenvalues of $K$ at most $1+\eta$, with $\eta\downarrow0$ slowly enough that $b_n/(n\eta^2)\to0$. The omitted weight satisfies

$$
 R=\operatorname{Tr}((I-P)K)/n
 \le (1+\eta)\|K-I\|_F^2/(n\eta^2)=o(1).
$$

Replace $F(x-y)$ by $|w(y)^*P w(x)|^2/n^2$. Its integral in $x$ is at most $(1+\eta)/n$. Pointwise the change is at most $2\|(I-P)w(x)\|/\sqrt n$ by subtracting squared moduli. For $x\in U$ integrate just over $|y-x|\le k$ and then average in $x$. Cauchy–Schwarz gives

$$
 \mu(U)\phi(k)-4k\sqrt R\le (1+\eta)d(h+2k)/n.
$$

Taking $k\to\infty$ with $k=o(h)$ and $k\sqrt R=o(1)$ gives the same leading constant.

## An exact construction with visibility tending to one

For sufficiently large $n$ choose

$$
 r=\left\lfloor\frac{\log n-2\log\log n}{a}\right\rfloor,\quad
 s=\lceil n/r\rceil,\quad N=rs,\quad
 z=e^{-a(n-1)/N}.
$$

Use the same energy unit and dates as above. The low energies $i=0,\dots,r-1$ have multiplicities $g_i=\lceil z^{-i}\rceil$. The high energies $rj-1/2$, $j=1,\dots,s$, occur once each. As $z\to e^{-a}<1$ and $z^{-r}\le e^{ar}\le n/\log^2 n$, the number of low rows is $G=\sum_i g_i=O_a(n/\log^2 n)=o(s)$. The partition function is $Z=\sum_i g_i z^i+\sum_j z^{rj-1/2}=r+O_a(1)$. Thus $G+s\sim an/\log n$.

All half steps $m=rj-1/2-i$ from $1/2$ through $N-1/2$ occur once as pairs of energy values. Use the total upward mass

$$
 p_m^+=\frac{1-z^{N-m}}{N(1-z^N)}
$$

and reverse mass $z^m p_m^+$. Each residue on the half-shifted grid has mass $1/N$. Shifting the Fourier sum by half a step multiplies it by a phase, so every required nonzero lag still gives zero.

Number the low basis rows $\ell=0,\ldots,G-1$. Take $A$ with only a low-to-high block $M$ and its adjoint. For row $\ell$ of energy $i$, use

$$
 M_{\ell j}=e^{2\pi i\ell j/s}
 \sqrt{\frac{Z p_m^+}{g_i z^i}}.
$$

Summing over the $g_i$ rows implements the prescribed masses. Hence $A$ is centered with unit variance. To bound $\|A\|=\|M\|$, replace $\sqrt{1-z^{N-m}}$ by 1. The resulting matrix has orthogonal rows by the finite Fourier sum since $G\le s$. Their squared norms are at most $D=s Z/[N(1-z^N)]=1+o(1)$ because $g_i z^i\ge1$. By $1-\sqrt{1-u}\le u$, the change has squared Frobenius norm at most

$$
 \frac{D}{s}\left(\sum_i g_i z^{2i}\right)
 \left(\sum_j z^{2(N-rj+1/2)}\right)=O_a(1/s).
$$

Both sums are bounded geometric sums or dominated by them. This proves $v\to1$. It does not assert $v=1$ at finite $n$.

## The finite comparison at 177 dates

Take $a=900$, $v_0=1/2$, $h=1/60$. Suppose $d\le n=177$. Call levels $x_i\le h$ low. The total mass originating above the low levels is at most $2d e^{-15}$. In any interval of length $2h$ the exact identity bounds mass by $1/[n\cos^2(\pi h)]$. Indeed, about the midpoint the phases lie in an arc of length $2\pi h$ or less.

If there are at least two low rows, their transitions to low rows occupy $[-h,h]$. Each higher destination needs just one further interval, at most $d-1$ intervals in total. If there is only the ground row, its transitions to higher rows again need at most $d-1$ intervals. Its diagonal element satisfies $|A_{00}|\le\sqrt2(d-1)e^{-15}$ by centering. Its mass is then at most $2d e^{-15}$. In both cases

$$
 1\le\frac{176}{177(1-10h^2)}+4\cdot177\,e^{-15}<1 ,
$$

a contradiction. For the upper bound take the half-step construction with $r=1,s=177$. Its single row satisfies $\|M\|^2=Z\sum_m p_m^+\le Z\le1+\sqrt z/(1-z)<2$ since $z=e^{-900\cdot176/177}<1/4$. This proves the minimum 178.

**A cold limit for every finite n.** For $v_0=1/2$ and $n\ge2$, the minimum is exactly $n+1$ whenever
$$
 a>\sqrt{20n}\log(4n(2n-1)).
$$
Indeed choose $h=1/\sqrt{20n}$. If $d\le n$, there are at most $n-1$ low-source intervals as above, apart from the ground diagonal in the unique-low case. Its mass is at most $2(d-1)^2e^{-2ah}\le 2n e^{-ah}$. Hence total mass is at most
$$
 \frac{2n-2}{2n-1}+4n e^{-ah}<1 .
$$
The one-row construction at $s=n$ has $z=e^{-a(n-1)/n}<1/4$ throughout this regime. The example at 177 uses the slightly sharper direct estimate above.

Run **python3 -IBS visibility.py**. The [replay](visibility.py) checks the 182 residues, the failure of the same-order control, the rational cold bounds and a further half-step example. At $r=3,s=60,z=1/4$ it certifies 81 dimensions suffice for 177 dates with $a=(180/176)\log 4$ and $v>1/2$. The limiting claims follow from the proofs above.
