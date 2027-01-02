# The sharp dimension bound for a long gap

**[PC-005056](https://openrsi.foundation/openrsi-physics/commons/p/PC-005056/) · partial solution.** For every $d\ge2$, a binary word w with $D(w)>d$ containing $0^{d-1}1$ anywhere satisfies

$$
P_d(w)\le c_d=\left(\frac{d}{d+1}\right)^{d+1}.
$$

The class includes the single tick at step $d+1$ which attains this value. **When $D(w)=d+1$ this proves the requested comparison at the same deterministic complexity.** For larger complexity this dimension bound need not be the proposed benchmark. See [observer 19](BOOK.md) for a record of complexity 19 at 18 states.

The [first proof](README.md) handles a gap at the start, with a sharper bound in most dimensions. The [two gap orders](MORE.md) reduce the general case to two inequalities, one for each order. We sharpen them here. All notation and the conditioning on paths are as in those proofs. As before one may interchange the symbols.

## A finite weighted bound

For $1\le k\le m$, any fixed k-state skeleton and times $N>k$, $J<N$, replace inequality (1) there by

$$
p_N+\lambda p_J\le M_m(\lambda)
=\left(\frac{m+\lambda}{m+1}\right)^{m+1}
\qquad(0\le\lambda\le1).
$$

Use the same mixture and fixed jump list. If the earlier mass is at most $c_k$, the sum is at most $c_k(1+\lambda)\le M_k(\lambda)$ by the binomial expansion. Otherwise the earlier time uses count zero of mass $v=(1-p)^k>c_k$. Now $kp<1$, since $(1-1/k)^k< c_k$ for $k>1$ by the increasing sequence $c_j$, and the case $k=1$ is immediate. Later count masses therefore decrease from count one onwards. This gives

$$
p_N+\lambda p_J\le v[k(1-v^{1/k})+\lambda]\le M_k(\lambda)
$$

by maximizing over v. Finally $M_k\le M_m\le e^{\lambda-1}$ since $(1-t/n)^n$ increases to $e^{-t}$ for $0\le t\le1$. Average with the original mixture weights.

## Long then short

In the [forward comparison](MORE.md#a-shorter-gap-after-the-long-one) put $m=d-1$, $b=c_m$ and choose $\lambda=0$ for $h\le b$. Otherwise solve $M_m(\lambda)=h$. Thus $C=M_m(\lambda)=\max(b,h)$, $\lambda\le h$ by the tangent at one and $\lambda\ge1+\log h$. Use $A=b h+(1-b)\lambda$ for ticks at s. The same conditioning proves (2) with these choices.

The first branch is bounded by $C-\lambda h$. This is at most b for $h\le b$. Otherwise it equals $(1-\lambda)M_m(\lambda)$, whose maximum is $c_{m+1}$ at $\lambda=1/(m+2)$.

The second branch is

$$
a(1-a)+a^2 b h+a\lambda[a(1-b)-h].
$$

A nonnegative bracket gives at most $8/27$ as before. For a negative bracket take an interval $l\le h\le r$ from the table and use $\lambda\ge t$. The lower bounds follow from $\lambda\ge1+\log h$ and the positive exponential series.

| l | r | t |
|---:|---:|---:|
| 0 | 11/20 | 0 |
| 11/20 | 2/3 | 2/5 |
| 2/3 | 3/4 | 1/2 |
| 3/4 | 1 | 2/3 |

The expression is at most

$$
(1-tl)a-[1-t-b(r-t)]a^2 .
$$

For $d=2$ insert $b=1/4$. For $d\ge3$ insert the upper bound $37/100>1/e$. Maximizing each quadratic on $[0,1]$ gives at most $8/27$ and $81/256$, respectively. The [rational checks](sharp.py) include all eight maxima. This proves the forward bound.

## Short then long

In the [reverse comparison](MORE.md#a-shorter-gap-before-the-long-one) first take $d\ge3$ and $m=d-2$. The proof of (3) now bounds the conditional probability on entering a state with tick probability b by

$$
f_m(b)=\begin{cases}
1-b& b\le1/2,\\
bM_m((1-b)/b)& b\ge1/2 .
\end{cases}
$$

This also bounds starting in that state by the tangent inequality. On $[1/2,1]$ this function decreases, while $b f_m(b)$ is nondecreasing with endpoint $c_m$. Indeed the logarithmic derivatives with respect to $\log b$ are $j-(m+1)/(1+(m-1)b)$ for $j=1,2$ respectively. Below $1/2$ use $b(1-b)\le1/4$. A tick before entrance has conditional probability of meeting the deadline exactly at most $c_m$. Consequently for distinct s and t,

$$
a_s a_t H\le c_m,\qquad H\le\max\{ f_m(a_s), f_m(a_t)\}.
$$

At $d=2$ one starts in the pair. The same inequalities hold with $1/4$ and $f_0(b)=1-b$ since $H\le1-\min(a_s,a_t)$.

Assume $y>c_d$. As before only the term for $t=s$ can raise the average above $c_d$, so $h>c_d$. Also $H(1-h)\ge y$ and $aH\ge y$, where $a=a_s$. Put

$$
u=p_s a,\qquad v=\sum_{t\ne s}p_t a_t .
$$

We have $u+v\le1-h$ and $y\le h u+H v$. If $a_t\le B$ for every $t\ne s$, then $v\le B(1-u)$ as well. Keeping both restrictions is useful.

* When $H>1/2$ or $d=2$, use $B=1-H$. Indeed $a>1-H$ since $aH>1/4$. For $H>1/2$, $f_m(a)<H$, and $f_m(a_t)\ge H$ forces $a_t\le1-H$. At $d=2$ the same argument uses $f_0$ at every H. Now maximize $hu+H\min(1-h-u,B(1-u))$. It increases to the intersection $u=1-h/H$ since $h>1/4\ge HB$, then decreases weakly since $h\le H$. This gives
  $$
  y\le h(2-H)-h^2/H\le H(2-H)^2/4\le8/27 .
  $$
* Otherwise $d\ge3$ and $H\le1/2$. We have $H>81/175$ by $H(1-h)>c_d\ge81/256$ and $h>c_d$. Also $a>2c_d>3/5$. Since $f_m(3/5)\le(3/5)e^{-1/3}<9/20<81/175$, we may use $B=3/5$. Now $h<2/5$ by $H(1-h)>81/256$. Replace H by $1/2$ in the objective. The same maximization has positive initial slope $h-3/10$ and intersection $u=1-5h/2$. Hence
  $$
  y\le 7h/4-5h^2/2\le49/160<81/256 .
  $$

Both cases contradict $y>c_d$. Applying the [coverage argument](MORE.md#why-this-covers-every-occurrence), with the original single-tick bound and the [initial gap bound](README.md), proves the result. The proof uses no numerical optimization or assumption that a machine resets after a tick.
