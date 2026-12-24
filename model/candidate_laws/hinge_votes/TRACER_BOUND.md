# Why the first spread separates distance and launch change

[Hinge Votes](README.md) · [Measurements and domain](TRACER.md) · [Reader](tracer_inverse.py) · [Exact starting bounds](test_tracer.py)

**1 and 2a.** On a unique shortest path in the prepared quiet domain, the first spread divided by the ordinary received magnitude determines both the number of contacts and the relative launch change in exact arithmetic. The following bounds do not require a distant detector to know the intervening signs. The final law remains open.

## One transfer

Use units of the ordinary magnitude. At position $n$ on the path take $p$ to be the incoming sign and $a=\pm1$ the sum of incoming signs there. Let $x$ be the quiet input on that lane, $A$ the sum of the three quiet inputs at a corner and $z=2m$ the quiet sum of input and output on any external lane. The quiet mean $m$ includes the retained lanes.

Write $v$ for the change in the incoming triple and $L=\|v\|_2$. At the first home on the path, $v$ is a signed permutation of $(0,0,u)$ with $u=1/2$ or $-1/3$. At every subsequent first arrival only one incoming lane can differ. An earlier change at that home would give a shorter path. Two changed inputs would give two shortest paths. The retained pair is therefore still quiet.

By the [reflection](README.md), the local square ratio and the change on an onward lane before routing are

$$
s=1+\delta,\qquad
\delta=\frac{2x\mathbf1^T v+L^2}{15},\qquad
v'=k(s)\left[v+\delta(D-\delta z)\mathbf1\right],\qquad
k(s)=\frac{2}{3+2s^2},\qquad D=m-A.
$$

Indeed the quiet retained sum is $5z/2-A$. Substitute the changed input and subtract the quiet output. The changed lane itself also has a direct reflection. The formula uses either of the other lanes. Routing preserves the norm and spread. In particular $w_{n+1}=k(s_n)w_n$.

If the next incoming sign is $r$, the outgoing sign here is $-r$. The unused third sign must be $a-p+r=\pm1$. The sum $a$ alternates. The [reader](tracer_inverse.py) tries every word satisfying these constraints. It represents the two repeated changes by one number and the excess of the exceptional entry by another. Including words that a particular sphere lacks can only add alternatives.

## A uniform contraction after four steps

The [steady solution](PHASES.md) for the mean gives, at even $n$, $m=\cos(n\theta)$ and $y=\sin(n\theta)$, where $\sin\theta=1/5$. At odd $n$ put $m=a\sin(n\theta)$ and $y=-a\cos(n\theta)$. In both cases

$$
m^2+y^2=1,\quad x=m+\kappa y,\quad
\kappa=(1-5ap)/\sqrt{24},\qquad D=-2m+2y/\sqrt{24}.
$$

Thus $|x|\le\sqrt{5/2}$, $|D|<2.1$ and $|z|\le2$. Also $-5/2\le xD\le1$. To check the last bounds, the symmetric form for $xD$ has diagonal entries $-2$ and either $-1/3$ or $1/2$. Its off-diagonal entry has absolute value $5/\sqrt{24}$. Adding $5I/2$ to this matrix or subtracting the matrix from $I$ gives nonnegative diagonal entries and determinant.

For $L\le1/10$ one has $|\delta|\le( \sqrt{30}+L)L/15<0.4L$ when $L>0$. The linear part inside the square brackets is

$$
\left(I+\frac{2xD}{15}\mathbf1\mathbf1^T\right)v .
$$

Its norm is at most $1.4L$ because the eigenvalues are $1,1,1+2xD/5$. The remainder has norm at most $\sqrt3(2.1/15+2(0.4)^2)L^2<0.8L^2$. Consequently

$$
\|v'\|\le \frac{2(1.4+0.8L)}{3+2(0.96)^2}L\le\frac23 L .
$$

## Disjoint bands

Let $W_n=w_n/(2/5)^{n-1}$. The [exact check](test_tracer.py) uses the five-lane reflection with a direct quiet recurrence, separately from the reader. It tests 8, 12, 20 and 32 sign and source choices at distances one through four respectively. Through those distances $0.33<W_n<0.35$ for the deficit and $0.45<W_n\le0.50$ for the surplus. At four, $0.335<W_4<0.48$ and $L_4<0.03$ in all cases.

The contraction gives $\sum_{n\ge4} L_n<0.09$ on any continuation, with the sum taken only over the path in use. The absolute derivative of $\log k(s)$ is $4s/(3+2s^2)\le\sqrt{2/3}<1$ for nonnegative $s$. Since $k(1)=2/5$, the accumulated absolute log change of $W$ from distance four is less than $0.4(0.09)=0.036$. The ratio to $W_4$ therefore lies between $0.964$ and $1/0.964$. This proves the [two stated bands](TRACER.md) at every distance.

The result uses the first arrival, an isolated launch, one shortest approach and the quiet solution throughout the required domain. Multiple approaches, changing gains and later interference need separate tests. At finite resolution the exponentially small raw width eventually ceases to distinguish alternatives.
