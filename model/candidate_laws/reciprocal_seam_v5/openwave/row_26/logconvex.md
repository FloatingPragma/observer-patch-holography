# One launch tests either orientation of a monotone areal ruler

**OW-26 · 2a → 2b.** Use just the $+i/2$ launch on **either**
[World guide](../../research/holography/common/settled/walk/README.md)
in the [paired clocks and prompt returns](ruler.py). At contacts
1, 2, 3, 6 the [simulated records](ruler.json) exclude the following
joint static interpretation, even allowing the contact spacings to
represent unequal radial distances.

* Use positive lapse squared proportional to
  $F(a)=1-\mu/a-La^2$ at positive areal radius $a$, with $\mu,L\ge0$
  and inverse radial coefficient proportional to $F$. This includes
  Schwarzschild, de Sitter and Schwarzschild–de Sitter with arbitrary time gain.
* Take the paired tick rates $t_j$ to be stationary clock rates, so
  $F(a_j)=A y_j$, $y_j=2t_j^2$, with **one** unknown $A>0$.
  The radii either increase ($s=+1$) or decrease ($s=-1$) with contact index.
* Let the tagged prompt trip follow radial light on this same
  static band. In source clock units its time to radius $a$ is
  $T=\text{constant}+s C\int^a du/F(u)$, $C>0$, directly from the
  radial null condition. This absorbs a common conversion, the
  return leg and a fixed delay. Use differences between stations.

These are physical hypotheses. The two banks use different readouts.
On fresh copies prepare the amplitudes $(2,i)/\sqrt5$ for orders
$(4,0),(0,4)$ immediately before contact 0. The exact departure
probability is $\alpha=.9$. The [monitored walk](arrival.py) with
a parked reference at contact $j$ gives the paired
rate $t_j=\sqrt{(1-\alpha/j)/2}$ up to the stated truncation. The
[direct path](prompt.py) takes $j$ source appointments with probability
$2\alpha/4^j$. Require the mirror record and count all attempts.
A local occupancy alone need not be a returned signal.

## Four exact stations

For any $0<\alpha<1$ neglect truncation in this paragraph. Increasing
levels rule out constant $F$. First use the branch where $sF'>0$,
so the levels rise in the direction of travel. This requires $\mu>0$
outward or $L>0$ inward, since $F'=\mu/a^2-2La$.
Interpolate the **levels** by $F(a(x))=A(1-\alpha/x)$, without assuming
any spatial interpolation of the apparatus. Then
$T'=C\alpha/[x(x-\alpha)|F'(a)|]$. With primes on $F$ taken in radius,
put $P=-F''/(F')^2$. The identity

$$
3(F'')^2-2F'F'''=12L(L+4\mu/a^3)\ge0
$$

gives $dP/dF\ge P^2/2$. Since $d\log|F'|/dF=-P$ in either direction,
differentiating twice gives

$$
(\log T')''\ge (x-\alpha)^{-2}-x^{-2}
+\frac{(A\alpha P/x-2)^2}{2x^2}.
$$

Thus $T'(x)/(x/(x-\alpha))$ is log convex. For $2\le x\le3$
the ratio $T'(x-1)T'(x+1)/T'(x)^2$ is at least
$(1-1/x^2)/(1-1/(x-\alpha)^2)$, decreasing to $R$ at 3.
Integrating by Cauchy–Schwarz with $D_{ij}=T_j-T_i$ yields

$$
D_{12}D_{34}\ge R D_{23}^2,\qquad
R=\frac{8/9}{1-1/(3-\alpha)^2}.
$$

This gives $200/189$ at $\alpha=1/2$ and $392/341$ at $.9$.
The observed equal increments violate both predictions.

## Finite clock bands

A second argument handles errors directly. Use stations 1, 2, 3, 6
and write $dT/dy=1/(y v(y)^2)$ with
$v(y)=\sqrt{|F'(a(y))|/C}$. Using $da/dy=A/F'$ twice yields

$$
\frac{v''(y)}{v(y)}
=-\frac{A^2[3(F'')^2-2F'F''']}{4(F')^4}\le0.
$$

In particular, pure de Sitter ($\mu=0$, $L>0$) requires the inward
orientation. Here $v^4=4L(1-Ay)/C^2$ gives the same concavity directly.
Compare to the positive affine function
$v_0(y)=\sqrt{3.6}(1-1.12y)$. Its time primitive is $G(y)/3.6$ where

$$
G(y)=\log\frac{y}{1-1.12y}+\frac1{1-1.12y}.
$$

The [interval check](test_logconvex.py) allows .005 on each recorded
raw clock rate **before** squaring, using the [clock checks](test_ruler.py).
It also works with .006 around the analytic rates. With subscripts
denoting stations it gives

$$
G_2-G_1>3.80,\qquad G_3-G_2<3.46,\qquad (G_6-G_3)/3>3.80 .
$$

Thus the comparator predicts longer, shorter, longer durations than
the observed 1, 1, 3, even with 3% error on each interval. In those
three successive intervals $v-v_0$ must somewhere have signs
$+,-,+$, impossible for a concave function. The coefficients of
$v_0$ are a mathematical witness chosen in analysis.

**Last station.** With both coefficients positive, $F$ is strictly
concave and has one peak. In either direction, increasing levels mean
only the last station can reach or pass it. If it passes the peak, its
level was reached earlier between the penultimate station and the peak.
Using that first radius only shortens the last travel interval. This
reinforces the exact lower bound on $D_{34}$ for the actual trip and
preserves the final positive sign in the finite comparison. A station
at the peak is covered by an endpoint limit since $F>0$ there.
The argument assumes one monotone radial path and leaves negative
$\mu$ with inward travel outside its scope.

Without the proposed radial law the exact single-launch data can fit.
For example $a(x)=x-\alpha\log x$ and $F(a(x))=1-\alpha/x$ give a
constant optical increment. The exclusion concerns these two readers
on this apparatus. It establishes no gravitational strength or source.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_logconvex" "$p.test_ruler"
~~~
