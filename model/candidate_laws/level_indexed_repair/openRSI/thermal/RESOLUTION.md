# How precisely must an observer measure the zeros?

**2a · [PC-008733](https://openrsi.foundation/openrsi-physics/commons/p/PC-008733/).** For $a=2\log n$ and $v=1/2$ the exact minimum dimension is asymptotic to $5n/6$. It drops to $n/2$ to leading order if the permitted sum of squared errors grows faster than $n/a^2$ while remaining $o(n)$. An error budget of order $n/a^2$ interpolates between these answers. Use simultaneous bounds on both quadratures at all date pairs. No uncertainty budget is inferred from the payment books.

Keep the notation and assumptions of [the exact comparison](CRITICAL.md) and now allow $\Vert K-I\Vert_{F}^2\le b_n$ with $a^2 b_n/n\to\kappa\in[0,\infty]$. Fix the nonnegative budgets before minimizing at each n. The diagonal remains exactly one. Then the limiting dimension divided by $n$ is

```math
\min_{0\le y\le1/2}\left(1-y+\frac{Cvy}{1-vy}\exp\left[-\frac{1}{\pi}\sqrt{\frac{\kappa}{2y}}\right]\right).
```

At $y=0$ use the value one. For $\kappa=\infty$ require additionally $b_n=o(n)$ and interpret the exponential as zero for positive $y$.

## Lower bound for finite $\kappa$

Write $E=K-I=V^{\ast}V-I$, so $\Vert E\Vert_{F}=O(\sqrt n/a)$. The low-to-low mass bound now costs a factor $1+\Vert E\Vert_{F}$ by the same midpoint test. Consequently $\Vert (I-P)V\Vert_{F}^2=O(1+\Vert E\Vert_{F})=o(n/a)$. Keep the same $W,F,J,R,S$ but with

```math
h=\tfrac12-\gamma/a,\qquad c=\pi h/2
```

for a fixed constant $\gamma>0$. The tail length is now $\pi(q_i+\gamma)_{+}/a$. The elementary absolute bounds on the tail are unchanged apart from constants depending on $\gamma$.

The leading-order near-equality argument holds with an isometry $V_0$ replacing $V$ in the core estimates only. Extend the polar factor on any null space to obtain $\Vert V-V_0\Vert_{F}\le\Vert E\Vert_{F}$, since $|\sqrt u-1|\le|u-1|$ for $u\ge0$. If $d^2<n$ first append zero rows and extend all row projections by zero. Give J either sign on each added row. The scalar integral identity uses the actual $V$ and $WF=0$. Replacing both occurrences of $V$ in its core integrand by $V_0$ costs $O(n/a)=o(n)$ uniformly, by Cauchy–Schwarz and $\Vert V\Vert_{F}=\sqrt n$. Also $\Vert PR\Vert_{F}^2=t+O(n/a)$. Thus the nonnegative isometric core deficits still have integral $o(n)$. Apply the near-equality argument to $V_0$, retaining the actual $F$. This proves the same bounds on $(I-D^2)F$, $F^{\ast}DF$, and $t\le n/2+o(n)$ as before. The row estimates (3)–(5) transfer back to $V$ because replacing $V_0$ by $V$ changes every list of squared row norms in summed absolute distance by $O(n/a)=o(n)$. In (4) this includes the list of the full row norms $n p_{ij}$. The sharp tail estimate therefore still applies with $\max(0,1+q_i)$ replaced by $\max(0,\gamma+q_i)$.

In detail, for any bounded diagonal multiplier M the replacement costs at most $\Vert V-V_0\Vert_{F}\Vert M\Vert$ in $(V-V_0)MF$ measured in Frobenius norm. Thus on the truncated tail with fixed cutoff B, changing both factors in the integrand costs $O(n/a)$ per unit length. Over its $O_B(1/a)$ length this gives $O_B(n/a^2)=o(n/a)$. For the remaining tail use the original row bounds on V. This uses no uniform operator norm bound on V.

For first-order accuracy use the actual $V$ in the core. Put

```math
U=\operatorname{Tr}(FF^{\ast}E),\qquad W_1=\operatorname{Tr}(DFF^{\ast}D E).
```

Both are $O(n/a)$. We have $\Vert R\Vert_{F}^2=t+U$. Uniformly for $0\le b\le c$,

```math
\begin{aligned}
 \Vert VD\sin(bD)F\Vert_{F}^2 &\le \sin^2 b\, [t+U+o(n/a)],\\  \Vert VD\cos(bD)F\Vert_{F}^2 &\le \cos^2 b\, [t+W_1+o(n/a)] .
 \end{aligned}
```

To see this, divide each diagonal multiplier by $\sin b$ or $\cos b$ respectively, taking the continuous limit at zero. The resulting multipliers are contractions. Applied to $F$ they differ in Frobenius norm from $F$ or $DF$ respectively by $o(\sqrt n)$, uniformly, by the scalar bounds by a constant times $1-r^2$ on the differences at $r\in[-1,1]$ and by $(I-D^2)F=o_F(\sqrt n)$. Thus the two outer products differ from $FF^{\ast}$ or $DFF^{\ast}D$ in Frobenius norm by $o(\sqrt n)$ via the contraction bound. Testing against $E$ changes their traces by $o(n/a)$. The trace of the identity part is bounded by $t$.

Cauchy–Schwarz and the arithmetic mean inequality give

```math
\int_0^c f(b)\,db
 \le (1-\cos c)(t+U)+\sin c\left(t+\frac{U+W_1}{2}\right)+o(n/a).
```

Subtract from $\Vert PR\Vert_{F}^2=t+U-o(n/a)$, expand at $\pi/4$ and compare to the tail as in the exact case. Using $(q+\gamma)_{+}\le e^{q+\gamma-1}$ yields

```math
\gamma t+\frac{a}{2\pi}(U-W_1)
 \le e^{\gamma-1}\frac{g}{C_n Zv}+o(n).
```

Both $FF^{\ast}$ and $DFF^{\ast}D$ are positive contractions of trace at most $t$, so
$|U-W_1|\le\sqrt{2t}\Vert E\Vert_{F}$. On a subsequence with $t/n\to y>0$ choose $\gamma=1+D_0$, where $D_0=\sqrt{\kappa/(2y)}/\pi$. This gives

```math
\liminf g/n\ge\frac{Cvy}{1-vy}e^{-D_0}.
```

The rest follows from $d\ge n-t+g$. When $\kappa=\infty$ and $b_n=o(n)$, the leading near-equality argument still applies, replacing $O(n/a)$ costs there by $o(n)$. In particular $t\le n/2+o(n)$ suffices for the claimed lower bound.

## Upper bound for nonzero budget

The case $\kappa=0$ follows from the exact construction. For $0<\kappa\le\infty$ choose a minimizing $y$. It is positive and has

```math
r_\ast =\frac{Cvy}{1-vy}e^{-D_0}< y
```

because the objective is below one for some sufficiently small positive $y$. For $\kappa=\infty$ choose $y=1/2$ and $D_0=\infty$. Fix $0<D'<D_0$ close enough to the endpoint, or sufficiently large when the endpoint is infinite, so that $r'=Cvy e^{-D'}/(1-vy)<y$. Use the same dates and high destinations as in the [two groups of dates](CRITICAL.md#matching-upper-bound). The only energy change is to replace the replica origin $x$ by $x'=x-D'/a$, still positive. Consequently $n e^{-a x'}\to e^{D'}/C$. Choose $g=\lceil rn\rceil$ with $r$ slightly above $r'$ and below $y$. Assign upward weights $1/N$ to all assigned transitions, splitting the replica weight equally within each group, then rescale the observable to unit variance. The reverse mass and the change due to rescaling are smaller than every inverse power of $n$, since every upward gap is at least $P-x$. All norm estimates are the same with $C$ replaced by $Ce^{-D'}$. Thus the observable meets the visibility bound.

Only the $t$ upward phases of the paired minus frequencies have moved, each by $D'/a$. Write $Q$ for the projection onto the corresponding $t$ normalized phase vectors on the original $N$ dates. The difference of the upward table from the identity is $BQB^{\ast}-Q$, where $B$ modulates each date $u$ by $\exp(\pm 2\pi i u D'/a)$, with sign depending on the phase convention. Replace $B$ by $B_0$ constant on each cluster at its first date. The operator norm error is $O_{D'}(m^{-2}/a)$ since each cluster has width $O(m^{-2})$. The change to the difference matrix is $O_{D'}(\sqrt{t} m^{-2}/a)$ in Frobenius norm. The compression of $B_0$ to $Q$ is scalar $(1+e^{\pm 2\pi i H D'/a})/2$ times the identity there. This follows from the orthogonality of the selected minus columns within each cluster, each restricted column having squared norm $1/2$. Thus

```math
\Vert B_0 Q B_0^{\ast}-Q\Vert_{F}^2=2t\sin^2(\pi H D'/a).
```

Deleting a date if necessary cannot increase the Frobenius error, so

```math
\limsup (a^2/n)\Vert K-I\Vert_{F}^2\le2\pi^2 y (D')^2<\kappa .
```

First let the replica slack decrease to zero, then let $D'$ increase to $D_0$. This proves the upper bound including the infinite-budget-ratio regime.

## Diverging offsets

For $a\sim2\log n$ and $\lambda_n=a-2\log n\to-\infty$, the [same two bounds](CRITICAL.md#diverging-offsets) give a limit of $1/2$ for every $b_n=o(n)$. For $\lambda_n\to+\infty$ with finite $\kappa$, the limit is one. Indeed, compare from below at $a'=2\log n+\lambda$ for each fixed $\lambda$, keeping the budget unchanged. Then $(a')^2b_n/n\to\kappa$. As $\lambda\to+\infty$, the cost term in the displayed minimum diverges uniformly on every $[\delta,1/2]$ with $0<\delta<1/2$, forcing the minimizing $y$ to zero. The exact construction still gives the upper bound. This argument does not cover simultaneous divergence of $\lambda_n$ and $a^2b_n/n$ to $+\infty$.

The [finite check](critical.py) tests the projection error numerically on 8, 16 and 32 dates, using exact rational arithmetic for the frequency identities. Run `python3 -IBS critical.py`. The limit proof is independent of this numerical check.
