# Two interiors with nonnegative null Ricci curvature

[Which observer comparison this answers](README.md) · [Inequalities](bounds.py)
· [Values](bounds.json)

## 2b · The ruler

Use dimensionless coordinates $\tau=t/L$ and $u=r/L$ with $0\le u\le 1$.
Give the observer at the centre the metric

$$
 L^{-2}ds^2=-d\tau^2+du^2+W(\tau,u,n)d\Omega^2,\qquad
 W=u^2-C,\qquad C=A p_a+B p_b,\qquad
 p_j=e^{j(1-1/u)},\qquad (a,b)=(13,3072).
$$

At a cut let $Q=1/(9k(n))$, where $k$ is the [fitted angular
response](../SKY.md). Set $B=1-Q-A$. In the shrinking example
$A$ starts at $1/6$ and grows by $\delta=1/72$ at each cut to $5/24$.
In the growing example reverse this sequence. Interpolate $A,Q$
with $z(s)=10s^3-15s^4+6s^5$ for fractional time $s$ between the
[assigned cut times](../RADAR.md). Continue by constants before
and after. This fixes the same $W=Q$ on the wall for both metrics.
A radial ray from the centre has unit speed and the same delay in
each. The physical transverse ruler is $S=L\sqrt W$.

### Bounds on the inputs

For the real degree-$j$ coefficients $c_j$ in the [sampled
detector](../SAMPLING.md) put $M_j=\sqrt{2j+1}\|c_j\|$. The basis
vector has norm $\sqrt{2j+1}$ by rotation invariance and the
normalization in $d\Omega/(4\pi)$. On a great circle the rotation
generator has frequencies $-j,\ldots,j$ in axes with the orbit
in the equator. Hence its first and second derivatives have norms
bounded by $j$ and $j^2$ times the basis norm. The sums of $jM_j$
and $j^2 M_j$ bound the gradient and every unit directional Hessian
of $k$.

The [interval calculation](bounds.py) checks these sums below
$6/5$ and $4$ on all sixteen fits. To bound extrema, use colatitude
and longitude spacing $\pi/32$. A linear path in these angles has
length at most $\pi/(32\sqrt2)$ to the nearest grid point. At a
true extremum the gradient vanishes. Along the shortest great
circle to that grid point the error is bounded by half the squared
distance times the Hessian bound. With $10^{-14}$ added on either
side of each saved coefficient the result gives $1/5<k<1$.
Consequently

$$
 1/9<Q<5/9,\qquad
 |\nabla Q|\le4,\qquad |\Delta Q|\le64.
$$

Indeed $|\Delta k|\le8$ and the quotient gives bounds
$25(6/5)/9$ and $[25\cdot8+250(6/5)^2]/9$.
The same bounds hold by convex interpolation. Both coefficients
$A,B$ exceed or equal $1/6$, and $B\le8/9$. Since $p_j\le u^2$
for $j\ge2$, $W\ge Q u^2\ge u^2/9$. Both corrections vanish
with all spatial derivatives at zero. Setting them to zero there
gives a regular centre, as the correction to the Cartesian spatial
metric is $-(C/u^2)(I-nn^\top)$. The metric is twice continuously
differentiable through the cuts.

Use subscripts $t,r$ below for **dimensionless** derivatives in
$\tau,u$. The shortest interval in $\tau$ is at least $11.5/50$.
The first two derivatives of $z$ in $s$ have magnitudes below 2
and 6, giving bounds 9 and 114 in $\tau$. The change of $B$
per interval is at most $h=4/9+\delta$. Thus

$$
 |A_t|\le1/8,\quad |A_{tt}|\le2,\quad
 |B_t|\le6,\quad |B_{tt}|\le70,\quad
 |\nabla B_t|\le 18\cdot4 .
$$

### All directions

Set $f=\log\sqrt W$. Here $k$ denotes a null vector. For such a vector in the scaled coordinates
take base components $(1,c)$, $|c|\le1$, and angular component
$\sqrt{1-c^2}\,e/\sqrt W$ with $e$ a round unit vector.
Besides the intrinsic angular connection of $W d\Omega^2$, the
mixed symbols are $\Gamma^i_{AB}=-g^{ij}f_j g_{AB}$ and
$\Gamma^A_{iB}=f_i\delta^A_B$ for the scaled metric, with lower
case indices in the base. In the Ricci tensor the base block is
$-2(f_{ij}+f_i f_j)$, the mixed block is $-\partial_A f_i$,
and the angular block in round components is
$[1-\Delta f+(W_{tt}-W_{rr})/2]\,\gamma_{AB}$.
Contracting and multiplying by $W$ gives

$$
 \begin{aligned}
 W\,\mathrm{Ric}(k,k)
 &=c^2 R+(1-c^2)P+cJ
 -2\sqrt{1-c^2}\sqrt W\,e\cdot\nabla(f_t+c f_r),\\
 R&=-W_{tt}-W_{rr}+(W_t^2+W_r^2)/(2W),\\
 P&=1-\Delta f-(W_{tt}+W_{rr})/2+W_t^2/(2W),\\
 J&=-2W_{tr}+W_t W_r/W .
 \end{aligned}
$$

To bound the first two terms use
$W_r^2/(2W)\ge (2u-C_r)^2/(2u^2)\ge2-2C_r/u$ and
$\Delta f\le |\Delta W|/(2W)$. For $j=a,b$ we have
$p_j'=jp_j/u^2$ and $p_j''=j(j-2u)p_j/u^4$.
As $j\ge6$, $p_j''/2\ge2p_j'/u$. Therefore
$c^2 R+(1-c^2)P$ is bounded below by

$$
 C_{rr}/2-|C_{tt}|-9\cdot32\,p_b/u^4 .
$$

The coefficient of $C_{rr}$ before subtracting
$2c^2 C_r/u$ is $(1+c^2)/2$, which explains the factor $1/2$
retained here. For the mixed terms take $d=1/8$, $D=6$,
$M=5/24$, $N=8/9$, $G=4$. Then

$$
 \begin{aligned}
 u^4 |J| &\le 2ad p_a +2bD p_b
   +9\left[d(2+aM)p_a+
   \{D(2+aM)+(d+D)bN\}p_b\right],\\
 2u^4\sqrt W\,|\nabla(f_t+c f_r)|
 &\le [3G(18+b)+27G(2+d+D+aM+bN)]p_b .
 \end{aligned}
$$

For the first line expand $|W_t W_r|/W$ with $1/W\le9/u^2$,
$|W_t|\le d p_a+D p_b$ and
$|W_r|\le2u+(aM p_a+bN p_b)/u^2$. Drop factors $p_j\le1$
keeping $p_b$ in cross products. For the second line put
$V=W_t+cW_r$. Bound $|\nabla V|/\sqrt W$ and
$|V|\,|\nabla W|/W^{3/2}$ with
$|\nabla V|\le G(18+b/u^2)p_b$ and $|\nabla W|\le G p_b$.

Finally $u^4 C_{rr}/2\ge[a(a-2)p_a+b(b-2)p_b]/12$.
Combining these estimates in [rational arithmetic](bounds.py)
gives

$$
 u^4 W\,\mathrm{Ric}(k,k)\ge
 \frac{263}{192}p_a+\frac{1059015}{4}p_b .
$$

This is positive away from the centre, where curvature vanishes.
The [component check](test_bounds.py) uses the four-coordinate
connection of the diagonal metric at sampled directions and times.
The inequalities cover the continuous domain.

### A sign check for every timelike observer

Write $G$ for the Einstein tensor in this section. The same bounds apply before adding
any vacuum term. With $T=\partial_\tau$ and $v$ a unit spatial
direction, contraction of the blocks gives

$$
 W G(T,T)=1-\Delta f-W_{rr}
           +(W_t^2+W_r^2)/(4W)
 \ge C_{rr}/2-9\cdot32\,p_b/u^4.
$$

Here $C_{rr}/2\ge C_r/u$. The radial part of $W G(T,v)$
has magnitude at most $|J|/2$ and the angular part at most
$\sqrt W\,|\nabla f_t|$. Use the same two mixed bounds with
$c=0$ in the angular one. Even subtracting their full right
sides, divided by $u^4$, leaves at least the lower bound found
for $W\,\mathrm{Ric}(k,k)$. Thus $G(T,T)\ge |G(T,v)|$. For
$0\le\beta<1$ expand

$$
 G(T+\beta v,T+\beta v)
 =\beta^2\mathrm{Ric}(T+v,T+v)
 +(1-\beta)[(1+\beta)G(T,T)+2\beta G(T,v)]\ge0 .
$$

This geometric sign test treats both interiors alike. A weak
energy condition on an independently measured source would also
require its identification and a choice of vacuum term.

### Volume

In units $4\pi L^3/3$ the proper volume at fixed $\tau$ is
$3\int_0^1\langle W\rangle\,du$. Put $x=1/u-1$.
Since $e^{-2x}\le (1+x)^{-2}\le1$, the integral of $p_j$ lies
between $1/(j+2)$ and $1/j$. The $A$ contribution controls the
sign of every change since

$$
 3\left(\frac{\delta}{a+2}-\frac h b\right)
 =\frac{859}{368640}>0.
$$

This bounds the magnitude of the change between cuts. In each
interval the change is linear in $z$.

### Two comparisons on the stationary last cut

Use the [relay assumptions](../RELAY.md). Write
$U_A(r)=\sqrt{r^2-L^2 A p_a(r/L)}$. In the shrinking case a
constant-radius arc at 45 takes at most $\theta U_{5/24}(45)$.
In the growing case the function $U_{1/6}$ is 1-Lipschitz.
Squaring the derivative bound reduces it to
$A a^2 p_a\le4u^3(a-u)$, true since $p_a\le u^3$ and
$a^2/6\le4(a-1)$. A path returning to 45 within seven stays
in $[41.5,48.5]$. There the difference $U_{1/6}-S$ is at
most $E=3 L^2 p_b(48.5/L)/41.5$ by $S\ge r/3$.
For maximum radial excursion $x$ put $Y=U_{1/6}(45)-E$.
The path takes at least
$\sqrt{4x^2+\theta^2(Y-x)^2}\ge\theta Y/\sqrt{1+\theta^2/4}$
by the radial and angular distance bounds.

For the radial null reading normalize the vector by physical
rest time, dividing its scaled components by $L$. At or beyond
the last cut both time derivatives vanish. The curvature for
either radial direction is then

$$
 \mathrm{Ric}(k,k)=L^{-2}
 \left[\frac12(W_r/W)^2-W_{rr}/W\right].
$$

The [bounds](bounds.json) enclose the result at $u=45/L$ using
$0\le B\le1$ in the fast correction, widening $L$ by 0.001 and
the relay angle by $10^{-8}$ radians. The [checks](test_bounds.py)
include a centred difference of $S$ and a separate bound over
radial excursions. Their interpretation requires the same
[apparatus and source](README.md).
