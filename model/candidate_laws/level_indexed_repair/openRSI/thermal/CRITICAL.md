# The transition at twice the logarithm of the sample count

**2a · [PC-008733](https://openrsi.foundation/openrsi-physics/commons/p/PC-008733/) · [Interval comparison](CROSSOVER.md).** At $a=2\log n$, if the measured variance is at least half the square of the largest absolute reading of the centered signal, the minimum dimension for perfect decorrelation is **asymptotic to $5n/6$**. The [error calculation](RESOLUTION.md) determines how precisely the zeros must be measured for this fraction to hold.

Let $n$ dates lie in an interval of length $T$. The dates are free. Fix the sequence of temperature and interval ratios a below before minimizing at each n. A centered Hermitian observable $A$ has unit thermal variance and $\Vert A\Vert ^2\le 1/v$, for fixed $0<v<1$. The thermal state is Gibbs at positive inverse temperature $\beta$. Suppose the normalized correlation matrix $K_{jk}=\operatorname{Tr}\rho A(t_j)A(t_k)$ on the dates is exactly the identity, including both quadratures. Let $d_n$ be the smallest Hilbert space dimension over these choices. With natural logarithms, assume

```math
a=2\pi\beta\hbar/T=2\log n+\lambda+o(1),\qquad
 C=e^{\lambda/2},\qquad \lambda\in\mathbb R.
```

Then

```math
\lim_{n\to\infty}d_n/n
 = \min_{0\le y\le1/2}\left(1-y+\frac{Cvy}{1-vy}\right).
```

The minimizing $y$ is $(1-\sqrt{Cv})/v$ clipped to $[0,1/2]$, by differentiation. In particular when $\lambda=0$ the limit is strictly less than one for every fixed $v<1$. It reaches one for $Cv\ge1$. In the construction a fraction $y$ of the dates is saved in the count of high levels because two origins can share a destination. The cost of the second origins in the construction is $Cvy/(1-vy)$ per date.

## Lower bound

Write $x_i=E_iT/(2\pi\hbar)$ after shifting the lowest level to zero. All levels are counted with multiplicity. The Gibbs probabilities are $\rho_i=e^{-a x_i}/Z$, where $Z\ge1$. The mass from origin $i$ to destination $j$ is $p_{ij}=\rho_i|A_{ij}|^2$. Thus

```math
\sum_{ij}p_{ij}=1,\qquad p_i=\sum_jp_{ij}\le e^{-a x_i}/(Zv).
```

Take centered dates $u_l\in[-1/2,1/2]$ in units of $T$, and put $D=\operatorname{diag}(2u_l)$. With rows indexed by ordered pairs, the matrix

```math
V_{ij,l}=\sqrt{p_{ij}}\exp(2\pi i(x_j-x_i)u_l)
```

satisfies $V^{\ast}V=I$ by the identity correlation assumption. Every row has squared norm $n p_{ij}$. We may assume $d=O(n)$, since larger dimensions cannot improve the upper bound below.

### Keep only origins below one and destinations above one

For clarity the retained rows satisfy $x_i\le1<x_j$. Write $P$ for the diagonal projector retaining these rows and $s$ for the number of levels $x_j>1$. Then

```math
\Vert (I-P)V\Vert_{F}^2=O(1).
```

Indeed, origins above one give mass at most $d e^{-a}/v=O(1/n)$. For any interval of gap frequencies of width $1/2$, test the isometry on the normalized phase column of the midpoint with the compensating sign. All gap rows within that interval have squared overlap at least $n p_{ij}/2$, since the angles relative to the midpoint lie in $[-\pi/4,\pi/4]$. Thus such an interval has mass at most $2/n$. Four intervals cover the gaps in $[-1,1]$ for rows with both energies at most one.

Set

```math
h=\tfrac12-1/a,\qquad c=\pi h/2,\qquad c_\ast =\pi/4,\qquad
 z_{ij}=\pi(x_i-h/2).
```

Multiply each retained entry by $\exp(i z_{ij}D_{ll})$ and set all other entries to zero. Call the resulting matrix $W$. Its phase depends only on $j,l$ and hence $\operatorname{rank}W\le s$. Choose an $n\times t$ matrix $F$ with orthonormal columns in its kernel, where $t=n-s$ when $s<n$. If $s\ge n$, the claimed lower bound already holds. Along any subsequence with $t=o(n)$ it also holds. In what follows pass to a subsequence on which $t/n\to y>0$. We prove $y\le1/2$ and a lower bound for the number of additional levels needed.

### A sharp bound on the effect of moving the origin phases

Put $R=VF$, $S=VDF$. Use the Frobenius inner product $\langle X,Y\rangle=\operatorname{Tr}(X^{\ast}Y)$. Write $J=\operatorname{diag}(\operatorname{sgn}z_{ij})$, choosing either sign at zero, and let $P_b$ retain the rows of $P$ with $|z_{ij}|\ge b$. The identity $WF=0$ gives

```math
\Vert PR\Vert_{F}^2
 =\int_0^\infty f(b)\,db,\qquad
 f(b)=
 \Re\langle R,P_b VD\sin(bD)F\rangle
 +\Re\langle R,-iJ P_b VD\cos(bD)F\rangle .
```

This follows by integrating the real and imaginary parts of $1-\exp(i z_{ij}D)$ separately on each row. The left side is $t-O(1)$. For $0\le b\le c_\ast$ the two summands are bounded above separately by $t\sin b$ and $t\cos b$. Indeed, the norms of the two diagonal multipliers are at most $\sin b$ and $\cos b$. The scalar functions $r\sin(br)$ and $r\cos(br)$ are nondecreasing on $0\le r\le1$, the second because $br\tan(br)\le\pi/4<1$. Thus

```math
\int_0^c f(b)\,db\le (1-\cos c+\sin c)t
 =\left(1-\frac{\pi}{\sqrt2 a}+O(a^{-2})\right)t .
 \tag{1}
```

Beyond $c$ only $x_i>h$ can contribute, with $J=+1$. Define

```math
q_i=a(x_i-1/2),\qquad C_n=e^{a/2}/n\longrightarrow C.
```

On these rows the integration length beyond $c$ is $\pi(1+q_i)/a$. For any $b$ the absolute value of the sum of the two row contributions is bounded by $2n p_{ij}$, by the row norm bound and the contraction of the multipliers and $F$. Also $n p_i\le e^{-q_i}/(C_n Zv)$. Consequently

```math
\int_c^\infty |f(b)|\,db=O(n/a).
 \tag{2}
```

More precisely the contribution restricted to $q_i>B$, for fixed $B>0$, has absolute integral $O((1+B)e^{-B}n/a)$, with implied constant independent of $B$.

### What near equality forces

By (1), (2) and the identity for $\Vert PR\Vert_{F}^2$, the integral on $[0,c]$ of the sum of the two nonnegative deficits from $t\sin b$ and $t\cos b$ is $O(n/a)+O(1)=o(n)$. On any fixed closed interval of positive length inside $(0,c_\ast )$, choose $b=b_n$ with both deficits $o(n)$. Cauchy–Schwarz in the first term then gives

```math
\Vert (I-P_b)R\Vert_{F}=o(\sqrt n),\qquad
 t\sin^2 b-\Vert D\sin(bD)F\Vert_{F}^2=o(n).
```

The second estimate implies $\Vert (I-D^2)F\Vert_{F}=o(\sqrt n)$, since
$\sin^2 b-r^2\sin^2(br)\ge(1-r^2)\sin^2 b$ for $|r|\le1$. In particular
$\Vert D\cos(bD)F-\cos(b)DF\Vert_{F}=o(\sqrt n)$.
The second deficit, with the first projection estimate, now gives
$\Re\langle R,-iJS\rangle=t-o(n)$. Because $\Vert S\Vert_{F}^2\le t$, we obtain

```math
\Vert S-iJR\Vert_{F}=o(\sqrt n).
 \tag{3}
```

For each fixed $b_0<c_\ast$ with $b_0>0$ the preceding choice of interval can be made above $b_0$, so $\Vert (I-P_{b_0})R\Vert_{F}=o(\sqrt n)$ as well.

Now $R^{\ast}S=F^{\ast}DF$ is Hermitian, while $iR^{\ast}JR$ is skew-Hermitian. Their Frobenius distance is $o(\sqrt n)$ by (3) and $\Vert R\Vert =1$. Both therefore have Frobenius norm $o(\sqrt n)$, by real orthogonality. In particular $\operatorname{Tr}(R^{\ast}JR)=o(n)$. The two signs carry $t/2+o(n)$ of the squared norm of $R$ each. For fixed $0<\delta<1/4$ let

```math
G=\lbrace i:1/2-\delta\le x_i\le1\rbrace ,\qquad g=|G|.
```

Taking $b_0$ close enough to $c_\ast$, the retained positive-sign rows with $|z_{ij}|\ge b_0$ all have $i\in G$ for large $n$.

We need a bound on the sum of two restricted row norms. Write

```math
L=[F,DF],\qquad B_{ij}=\Vert R_{ij,:}\Vert_{2}^2+\Vert S_{ij,:}\Vert_{2}^2.
```

The blocks of $L^{\ast}L-I_{2t}$ have Frobenius norms $o(\sqrt n)$ by the bounds on $F^{\ast}DF$ and $(I-D^2)F$. Its trace norm is $o(n)$ by Cauchy–Schwarz. This forces $2t\le n+o(n)$ by rank. Also $\operatorname{Tr}((LL^{\ast}-I_n)_{+})=o(n)$, since the nonzero eigenvalues of $LL^{\ast}$ and $L^{\ast}L$ agree. Hence

```math
\sum_{ij}(B_{ij}-n p_{ij})_{+}=o(n).
 \tag{4}
```

Indeed the summands are bounded by the corresponding diagonal entries of $V(LL^{\ast}-I_n)_{+}V^{\ast}$. By (3), the row norms of $R$ and $S$ differ by $o(\sqrt n)$ in Euclidean distance, so their squared norms differ by $o(n)$ in summed absolute distance. The positive-sign mass estimate and (4) imply

```math
\sum_{i\in G}p_i\ge t/n-o(1).
 \tag{5}
```

Since $G$ excludes at least one ground level and $p_i\le \rho_i/v$, this gives $1-1/Z\ge v t/n-o(1)$. In particular $\liminf Z\ge1/(1-vy)$.

### The first-order cost of the remaining rows

To match the constant in (1), truncate the part of the integral above $c$ to rows with $-1<q_i\le B$, keeping $B>0$ fixed. Its support is $c\le b\le c+\pi(1+B)/a$. On that interval uniformly

```math
D\sin(bD)F=F/\sqrt2+o_F(\sqrt n),\qquad
 D\cos(bD)F=DF/\sqrt2+o_F(\sqrt n),
```

where the errors are in Frobenius norm. These follow from $(I-D^2)F=o_F(\sqrt n)$ by the uniform Lipschitz bounds on the scalar functions near $|D|=1$ and $b=c_\ast +O_B(1/a)$. On the retained tail rows $J=+1$. By (3) and Cauchy–Schwarz the truncated integrand thus equals the sum of $B_{ij}/\sqrt2$ on its active rows up to $o(n)$ uniformly in $b$. Indeed its two terms both reduce to $\Vert R_{ij,:}\Vert_{2}^2/\sqrt2$ in summed absolute error $o(n)$, and the squared norms of $R$ and $S$ can be interchanged with that same error. Integrating and using (4) gives the upper bound

```math
\begin{aligned}
 \int_c^\infty f(b)\,db
 &\le \frac{\pi}{\sqrt2 a}
 \sum_{-1<q_i\le B}(1+q_i)n p_i
 +o_B(n/a)+O((1+B)e^{-B}n/a)\\  &\le \frac{\pi}{\sqrt2 a}\frac{g}{C_n Zv}
 +o_B(n/a)+O((1+B)e^{-B}n/a).
 \end{aligned}
```

The second line uses $1+q_i\le e^{q_i}$, the bound on $n p_i$ and the inclusion of the truncated origins in $G$ for large $n$. For fixed $B$ the little-oh tends to zero relative to $n/a$. Compare (1) with $\Vert PR\Vert_{F}^2=t-O(1)$ and then send $B$ to infinity. We get

```math
t\le \frac{g}{C_n Zv}+o(n).
```

The groups counted by $s$ and $g$ are disjoint. Combining $d\ge s+g$, $s=n-t$, (5) and $y\le1/2$ proves

```math
\liminf d/n\ge 1-y+\frac{Cvy}{1-vy}
```

along the chosen subsequence. Minimization gives the universal lower bound.

## Matching upper bound

Use an even number $N=2\lceil n/2\rceil=2m$ of dates and drop the last date if necessary. We work in the same units, with $a$ determined by $n$. Put

```math
L=m^3,\qquad H=\frac{1}{1+(m-1)/L},\qquad
 \Delta=H/L,\qquad P=1/\Delta,\qquad x=\frac{1}{2H}.
```

The dates are $k\Delta$ and $H+k\Delta$ for $0\le k<m$. They fit exactly in $[0,1]$ and are all integer multiples of $\Delta$. The special origin energy $x$ obeys $x=1/2+O(m^{-2})$, so

```math
n e^{-a x}\longrightarrow 1/C .
```

### An exact two-cluster Fourier sum

Use the $N$ positive frequencies

```math
f_{j,+}=P(1+j/m)+x/2,\qquad
 f_{j,-}=P(1+j/m)-x/2,\qquad 0\le j<m.
```

The phase columns of these frequencies on the dates, divided by $\sqrt N$, are orthonormal. For two frequencies with the same sign and distinct $j$, the first cluster gives the vanishing Fourier sum, and the second cluster multiplies it by a constant. For opposite signs the phase gained in passing to the second cluster is $-1$ for the difference frequency, since $PH=L$ is divisible by $m$ and $xH=1/2$. Thus the two clusters cancel. Uniform weight $1/N$ on the frequency set gives the identity on the dates.

Denote a frequency label by $r=(j,\pm)$ and write $\bar r=(-j\bmod m,\mp)$. Then $f_r+f_{\bar r}$ is a multiple of $P$, so reverse gaps at $-f_{\bar r}$ give exactly the phases of $f_r$. For $b_r=e^{-a f_r}$ take upward mass

```math
w_r=\frac{1-b_{\bar r}}{N(1-b_r b_{\bar r})}.
```

It obeys $w_r+b_{\bar r}w_{\bar r}=1/N$ exactly. Uniformly $Nw_r=1+O(e^{-a(P-x/2)})$, with error smaller than any inverse power of $n$.

### Count the levels and control the observable

Choose the minimizing $y$ above. First suppose $y>0$. Take $t=\lfloor yN\rfloor$ pairs of frequencies, for indices $0\le j<t$. There is a single ground level. Each of these $t$ pairs uses one high destination at $f_{j,+}$. Its two origins are the ground and an energy $x$ with multiplicity $g$. The latter produces the smaller gap $f_{j,+}-x=f_{j,-}$. At each of the remaining $m-t$ indices use two separate high destinations at $f_{j,+}$ and $f_{j,-}$, both served from the ground only. Thus

```math
d=1+g+N-t,\qquad Z=1+g e^{-a x}+O(N e^{-a(P-x/2)}).
```

Write $r_\ast =Cvy/(1-vy)$. We have $r_\ast /y=Cv/(1-vy)<1$. In the interior this ratio equals $\sqrt{Cv}$, while at $y=1/2$ it is at most $1-v/2$ by the derivative test. Fix any $r$ slightly above $r_\ast$ with $r<y$, and choose $g=\lceil rn\rceil$. Then $g<t$ eventually. It suffices to prove visibility for every sufficiently small fixed slack $r-r_\ast >0$ and then take the infimum over that slack.

Use a Hermitian observable with only the low-to-high block $M$ and its adjoint nonzero. In the ground row use real positive entries $\sqrt{Z w_{j,\pm}}$ for its assigned frequencies, one per destination. For origin row $\ell=1,\ldots,g$ use only the $t$ paired destinations and set

```math
M_{\ell j}=\exp(2\pi i\ell j/t)
 \sqrt{ Z w_{j,-}/(g e^{-a x})},\qquad 0\le j<t .
```

This gives exactly the upward masses $w_r$ and their required reverse masses, hence the identity table and unit variance. The observable is centered because its diagonal vanishes.

To bound $\Vert A\Vert =\Vert M\Vert$, first replace all $w_r$ in $M$ by $1/N$. The resulting rows are orthogonal by the finite Fourier sum, including orthogonality to the constant ground row on the paired destinations. Their squared norms are

```math
Z(1-t/N)\longrightarrow (1+r/C)(1-y),\qquad
 \frac{Zt}{N g e^{-a x}}\longrightarrow (1+r/C)\frac{Cy}{r}.
```

At $r=r_\ast$ the first limit is $(1-y)/(1-vy)<1/v$ and the second equals $1/v$. The latter decreases strictly in $r$, so for the stated small fixed slack both are strictly below $1/v$. Restoring the exact masses changes the matrix by $o(1)$ in Frobenius norm, since the relative errors decay faster than any inverse power and the comparison matrix has squared Frobenius norm $O(n)$. Thus visibility holds for all sufficiently large $n$. Taking the slack to zero gives $\limsup d_n/n\le1-y+r_\ast$.

If $y=0$ take only the ground and one high destination per frequency, with the same exact mass prescription. The single ground row has squared norm tending to one, so any fixed $v<1$ is allowed. The dimension is $N+1$, which gives the claimed bound also in this case.

## Diverging offsets

Suppose $a\sim2\log n$ and put $\lambda_n=a-2\log n$. For $\lambda_n\to-\infty$ the ratio $d_n/n$ tends to $1/2$. The [covering bound](CROSSOVER.md#a-bound-from-covering-frequencies) with $k=2$ gives the lower bound, and the [two-group construction](CROSSOVER.md#put-the-dates-in-groups) applies since $a/2-\log n=\lambda_n/2\to-\infty$.

For $\lambda_n\to+\infty$ the ratio tends to one. At fixed $\beta$, increasing $a$ shortens the allowed interval, so any fit still works at a smaller $a$ with the same physical dates. Compare from below with the formula above at any fixed offset $\lambda$ with $e^{\lambda/2}v\ge1$. The [one-row construction](CROSSOVER.md#when-the-extra-level-is-compulsory) gives the matching upper bound.

Run `python3 -IBS critical.py` to check the phase identities, the inverse pairing and the limiting ratio at visibility one half. The large-n argument is analytic.

These are existence and obstruction statements for a Gibbs fit on a prescribed family of readings. The dates may cluster arbitrarily closely and the high energies are unbounded along the sequence. No thermal preparation, bandwidth, physical temperature or visibility certificate for a particular set of observer records follows from this theorem.
