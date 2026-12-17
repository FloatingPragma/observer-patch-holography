# Stability of the three-rim comparison

**2b · What the measured tilts constrain.** Use the fixed-incidence XY
[plan](OVERLAP_PLAN.md), [reader](overlap.py) and [counts](overlap.json)
on v5 Level 202 fork 204, manifest SHA-256
e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a.
These are prepared comparisons. The bound assumes shared events and one
clock normalization across the three surveys.

Write $x_i=(47/64)^2,(48/64)^2,(49/64)^2$ in order,
$y_j=5/8,3/4,7/8$, $d_i=x_i/s_i^2$, $t_i=x_i+d_i>y_3$.
Here $s_i$ multiplies $w\cdot n$ inside the measured inverse hyperbolic
tangent. Set
$$
P_i(y)=\frac{d_i}{(t_i-y)^2},\qquad
e_j=\lambda_1P_1(y_j)+\lambda_3P_3(y_j)-P_2(y_j),
\qquad (\lambda_1,\lambda_3)=(97,95)/192.
$$
For uncertain $x_i$ use the linear interpolation weights at $x_2$.
The round comparison requires $P_i(y)=[1+B(y)(y-x_i)]/f(y)$,
so $e_j$ tests the dependence on $x$. An error of $\varepsilon$ in
each of three individual equalities permits $2\varepsilon$ in this
residual.

## An exact divided difference bound

Take $C=t_2$, $z_j=1/(C-y_j)$, $\delta_i=t_i-C$,
$h_i=C-x_i$ and $r_{ij}=1/(1+\delta_i z_j)$. Define
$$
F(z)=\sum_{i=1,3}\lambda_i\frac{h_i+\delta_i}{(1+\delta_i z)^2}-d_2.
$$
Then $F(z_j)=e_j/z_j^2$. The second divided difference gives the
following bound for positive and coincident poles alike.
$$
0\le\sum_{i=1,3}\lambda_i d_i\delta_i^2
      \left(\prod_j r_{ij}\right)\left(\sum_j r_{ij}\right)
\le \sum_j\frac{|e_j|}{z_j^2\prod_{k\ne j}|z_j-z_k|}.
$$
Indeed the second divided difference of $1/(a+\delta z)$ is
$\delta^2/\prod_j(a+\delta z_j)$. Take its negative derivative in $a$
at one. Every weight on the left is positive. Thus **zero residuals
force all three poles equal**, including cases where two coincide.

For example let $|C-1|\le .001$ from the middle clock alone, and
$|e_j|\le .01\,v^2$ with $0\le v\le1$. Then both outer poles satisfy
$$
-.0234\,v\le t_i-C\le .040\,v.
$$
The constants also cover the exchange reader's reported $x$ intervals.
To verify them, the three coefficients on the right sum to at most
$.0331$ (each increases with $C$), $.493\le\lambda_i\le .507$,
$.412\le h_i\le .462$ and $2.65<z_1<2.68$.
For $\delta_i\le0$, $d_i r_{i1}\ge h_i$ and all $r_{ij}\ge1$.
The left side therefore dominates $3(.493)(.412)\delta_i^2$.

For the positive side, $g_i(b)=(h_i+b)/(1+bz_1)^2$ is decreasing
and convex since $y_1>x_i$. The negative bound gives
$g_i(\delta_i)-h_i\le .0375v$ by the secant from $-.0234$ to zero.
If $\delta_i\ge .040v$, the secant from zero to $.040$ gives
$h_i-g_i(\delta_i)\ge .0424v$. For $v>0$ this forces
$|F(z_1)|\ge(.493\cdot .0424-.507\cdot .0375)v>.01v^2/z_1^2$,
a contradiction. The anchor on $C$ matters. Arbitrarily large distinct
poles make all three readings small.

## Resolution and metric conditioning

The exchange counts give central residual estimates below $.00010$ in
magnitude. The outer absolute limits are approximately $.00516,.01896,
.16421$. Thus $.01$ above is an illustrative tolerance, outside the
joint guarantee of this experiment. Using the tilt intervals directly
gives $|t_i-t_2|<.00042$ for the outer rims. That precision comes from
the calibrated shutters.

For a metric estimate let $m=(P_1-P_3)/(x_3-x_1)$ and
$I=P_3-m(y-x_3)$. The outer equations yield $f=1/I,\ B=m/I$.
Substitution of the reported exchange boxes, rounding outwards, gives

| $y$ | $f$ | $B$ |
|---|---|---|
| $5/8$ | [.3740,.3759] | [2.62,2.72] |
| $3/4$ | [.2454,.2544] | [3.82,4.17] |
| $7/8$ | [.1097,.1433] | [6.63,9.65] |

Here $P_i$ decreases with both $x_i$ and $t_i$ treated as independent
box coordinates. Bound $m$, then $I$, using interval endpoints. The
table assumes exact outer geometric equalities on the measured boxes.

**Why small residuals alone give no finite upper lapse bound.** At
$Y=7/8$ prescribe $P_i(Y)=a+89.6(Y-x_i)$ with small $a>0$.
Set $t_i=Y+(1+\sqrt{1+4P_i(Y)(Y-x_i)})/(2P_i(Y))$.
Then $I(Y)=a$. As $a\downarrow0$ the poles tend to
$(.99856753,1,1.00171793)$ and the residuals tend to
$(.00027172,.00018293,0)$. Both other intercepts stay positive.
Thus even residuals below $.0003$ allow $f(Y)$ arbitrarily large.
The measured tilt intervals exclude this control. Pointwise bounds do
not determine curvature between sampled depths.
