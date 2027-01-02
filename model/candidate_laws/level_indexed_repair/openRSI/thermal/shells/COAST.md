# How fast must both probes leave?

**OW-26 and OW-27 · 2a and 2b · bounded opening 1486.** In the [protocol](TRANSIT.md), 19 sends a massive probe to 40 at $X=312$ and 40 sends one to 19 at $X=728$. Each sender measures the same launch speed $0\lt v\lt 1$ in local light-speed units. Each receiver must see the probe pass with nonzero speed. In a static spherical vacuum band with the same two radii and the same cosmological term, **both trips require**

```math
v>v_{\ast},\qquad 0.5771600568289<v_{\ast}<0.5771600568291.
```

**Keep the calibration domain fixed.** [The wider comparison](SCAN.md) shows how the infimum rises to about 0.76527 when the same gains, radii and cosmological term must also fit the other purchases.

Comparing only the endpoint rates gives $v\gt \sqrt{4/15}$, about 0.5164. A probe can have enough energy for each endpoint and still turn back between them. The speed 0.6 in the protocol allows both crossings in some bands. No pair in this class works at 0.55.

[Count records](FRONTS.md) · [Clock and crossing assumptions](TRANSIT.md) · [Exact check](coast.py)

## What is held fixed

Use the first lap of command zero. The receipt counts at (19, 40) are (132, 180) at 312 and (180, 132) at 728. If each station's whole exposure lasts its own fixed gain times the square root of its count, and stationary proper durations within each trial have the corresponding lapse ratio, then

```math
R_X=F_{\rm recv}/F_{\rm send},\qquad
R_{312} R_{728}=q=15/11,\qquad L=q^2.
```

The two gains cancel. An independent measurement of the same product would suffice. This is a conditional prediction. The counts alone identify neither the proper durations nor the free probes.

Take the stations on one radial line at distinct fixed areal radii. On each trip require the static metric with $F^2=1-2M/r-\lambda r^2\gt 0$ throughout the band, radial proper length $dr/F$ in the outward direction and stationary lapse $F$. Allow different nonnegative $M$ in the two trials and any common real $\lambda$. The probes are free radial timelike test bodies. Require stationarity for the crossing. There is no prescribed deadline. Sharpness here concerns the product of the rates alone under these geometric assumptions. Further data, such as a known gain ratio, may narrow the class.

Call the inner-to-outer trial A and the other B, after choosing the radial order. A is 312 if 19 is inside and 728 if 40 is inside. Write $g=1/(1-v^2)$. The conserved energy per unit rest mass is $F_{\rm send}\sqrt g$, so along the radial geodesic

```math
\left(\frac{dr}{d\tau}\right)^2=gF_{\rm send}^2-F^2(r)
```

with $\tau$ the probe's proper time. For a launch toward the receiver, crossing with nonzero speed is possible exactly when

```math
g>\max_{\rm band} F^2/F_{\rm send}^2.
```

Equality at an interior maximum cannot carry the body across. At rest there the radial acceleration also vanishes and the static solution is unique. A strict gap suffices on the compact interval. In particular $g\gt \max(R_A^2,R_B^2)\ge q$.

## A bound using the whole path

We seek a threshold below $3/2\lt L$. It suffices to consider $g\lt L$. Since $R_A^2R_B^2=L$ and both squared ratios are below $g$, both exceed one. In units of the inner radius $r_i$, put

```math
y=r/r_i,\quad k=r_{\rm outer}/r_i>1,\quad x=\lambda r_i^2,\quad
a=2M_A/r_i,\quad b=2M_B/r_i,\quad f(y)=y-xy^3.
```

Write $D_m(y)=(f(y)-m)/y$ for the squared lapse with mass parameter $m$. Here $D_b(k)\lt D_b(1)$ forces $x\gt 0$ since $b\ge0$. Also $D_a(k)\gt D_a(1)\gt 0$ gives $f(k)\gt f(1)$. Thus $f$ has its maximum on the positive axis at $K=1/u\gt 1$ with $u=\sqrt{3x}$. Define $H=f(1)/f(K)=(3u-u^3)/2$.

At fixed $u$, replacing $b$ by zero and $f(k)$ by $f(K)$ in the following bound gives a lower limit for $a$.

```math
L=\frac{f(k)-a}{f(1)-a}\,\frac{f(1)-b}{f(k)-b}
\le \frac{1-a/f(k)}{1-a/f(1)}
\le \frac{1-a/f(K)}{1-a/f(1)},\qquad
a\ge a_0=\frac{(L-1) f(1)}{L-H}.
```

The first inequality uses $b\ge0$ and $f(k)\gt f(1)$. The second uses $a\ge0$. The maximum of $D_{a_0}$ is at $y_{\ast}=t/u$, with

```math
t^3=\frac{3u a_0}{2}=\frac{(L-1)H}{L-H},\qquad
G(u)=\frac{D_{a_0}(y_{\ast})}{D_{a_0}(1)}
=\frac{3L(1+t)}{(3-u^2)(1+t+t^2)}.
```

The derivative and the value at its zero are

```math
D'_{a_0}(y)=a_0/y^2-2xy,\quad D_{a_0}(y_{\ast})=1-t^2.
```

We have $u\lt t\lt 1$. The upper bound follows from $H\lt 1$, and $t\gt u$ is equivalent to

```math
L>\frac{(3-u^2)(1+u+u^2)}{3(1+u)},
```

whose right side is below $3/2$ for $0\lt u\lt 1$.

The comparison must also work if the real trip ends before this maximum.

* If $k\ge y_{\ast}$, the ratio $D_a(y_{\ast})/D_a(1)$ is nondecreasing in $a$, since $f(y_{\ast})\gt f(1)$ on the increasing branch of $f$. Thus the A probe requires $g\gt G(u)$.
* If $k\lt y_{\ast}$, use the A endpoint. As $b$ increases, $D_b(k)/D_b(1)$ increases. Therefore

```math
R_A^2=L\frac{D_b(k)}{D_b(1)}
\ge L\frac{1-xk^2}{1-x}
>L\frac{3-t^2}{3-u^2}>G(u).
```

The final comparison follows from $(3-t^2)(1+t+t^2)-3(1+t)=t^2(2-t-t^2)\gt 0$. This proves the same lower bound for every outer radius.

## The unique minimum and its realization

Define $h(z)=z^2(2+z)(1-z)/(1+z)$. Differentiating the formula for $t^3$ gives $3t'/t=H'(1-t^3)/(H(1-H))$, hence

```math
\frac{d}{du}\log G(u)=\frac{2u}{3-u^2}\left(1-\frac{h(t)}{h(u)}\right),
\qquad h'(z)=\frac{z(4-z-6z^2-3z^3)}{(1+z)^2}.
```

The function $h$ increases then decreases on $(0,1)$, with its peak between $1/2$ and $3/4$. Both $u$ and $t$ increase from zero to one, with $t\gt u$. While both are left of the peak the derivative of $G$ is negative. While both are right it is positive. When they straddle it, $h(u)-h(t)$ strictly increases. Thus the only minimum is at the unique $u_{\ast}$ satisfying $h(u_{\ast})=h(t(u_{\ast}))$.

The [rational certificate](coast.py) brackets $t$ by cubing rational endpoints, then compares $h$ on the two monotone branches. The expression for $G$ increases in its first argument $u$ and decreases in its second argument $t$ when varied separately. This gives

```math
\begin{aligned} 0.4902073535382&<u_{\ast}<0.4902073535383,\\ 1.4995060579034&<g_{\ast}:=G(u_{\ast})<1.4995060579036,\\ v_{\ast}&=\sqrt{1-1/g_{\ast}}. \end{aligned}
```

Take $u=u_{\ast}$, $k=1/u$, $x=u^2/3$, $a=a_0$, $b=0$. Since $a_0\lt f(1)$ and $f$ increases to $k$, both bands are static. Both inequalities for $L$ become equalities. One fixed ratio of station gains then matches both trials, since matching the first ratio fixes the second by their product. The A maximum gives exactly $g_{\ast}$. The B maximum is at the inner station and requires only $g\gt (3-u^2)/2$, whose right side is below 1.38. Hence every $v_{\ast}\lt v\lt 1$ works in this pair of bands. The infimum itself stalls the A crossing.

**Control.** Take $k=2$, $x=1/12$, $a=4576/6807$, $b=0$. The squared endpoint ratios are $1800/1331$ and $11/8$. Both are below $400/279$, the value of $g$ at speed 0.55. Yet at $y=8/5$ the A ratio is $249484/166375\gt 400/279$. At speed 0.6 the same two bands pass even at their maxima. Run `python3 -IBS coast.py` for the exact inequalities.
