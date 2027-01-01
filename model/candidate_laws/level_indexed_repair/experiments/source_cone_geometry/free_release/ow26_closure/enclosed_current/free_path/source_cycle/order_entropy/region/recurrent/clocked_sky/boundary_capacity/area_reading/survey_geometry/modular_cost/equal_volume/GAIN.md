# A fixed-volume entropy bound from one work survey

**2a and 2b · OPH-15 and OW-26.** Compare the two [ten-home
surveys](README.md) at observer 0. Calibrate an entropy bound on A
alone. The larger boundary measured in work units on B requires a
loss of at least **0.00231812832556 nats** in the entropy of the
last doors of 7 and 0. The independently counted loss is
**0.00232224682607 nats**. This is a retrospective test of a
finite inequality. The gain uses the first survey only.

[Sign and frequency checks](read.py) · [Numerical certificate](gain.py)
· [Underlying books](books.json.gz)

## The measurements and the family

Use a tree with three branches at 0, leaf 7 and passive branches
33 and 65. Keep the labelled work distances and the three-spoke
Gram matrix $C$ from the bilateral purchases. Write $V=\det C$
and $Q$ for the sum of its three principal minors of order two.
Use the [least-volume centred ellipsoid](../../../../../../../../../../../../../../../../experiments/tidal_shape/reply_area/three/SURFACE.md) through the
three displacements. Its volume is $4\pi\sqrt V/3$ and its surface
area is $A(Q,V)$. This specifies a work ruler for the comparison.

Set $x=1-p_{33}$ and $y=1-p_{65}$ using the mixed sections, and
$Z=2+3(x+y)$. Require the three **group totals** for 0's last
door toward 7, 33 and 65 to be $2/Z,3x/Z,3y/Z$ on the eight legal
pairs. A reference assigns equal probabilities within each group.
This is checked in every measured cycle and by enumeration for
every legal starting cycle on the two trees. We do not condition
on the index of the entrance. For other samplings the totals are
a hypothesis to check.

## Why volume fixes the sum

For $p=(1/3,1-x,1-y)$ and $w_i=1-p_i$, the
[work identity](../MIXED.md#why-the-same-readings-determine-an-entropy-cost)
gives $C=\operatorname{diag}(p)+3ww^T/Z$. Thus $C\mathbf1=\mathbf1$.
Expanding the rank-one determinant and using the unit eigenvalue gives

$$
V=\frac{2-x-y}{Z},\qquad
Q=\operatorname{tr}C-1+V,\qquad
\operatorname{tr}C=\tfrac13+2-x-y+
 \frac3Z\left(\tfrac49+x^2+y^2\right).
$$

Fixing $V$ fixes $x+y$ and $Z$. Put $m=(x+y)/2$ and
$d=|x-y|/2$. Then $Q=Q_0+6d^2/Z$ where $Q_0$ uses $x=y=m$.
This reduction uses the leaf at 7. It need not apply if 7 has
additional working neighbours.

## The bound

The pair entropy $H$ is at most the value for uniform weights in
each group, with the difference equal to relative entropy from
that reference. At fixed $V$ this upper envelope is

$$
h(Q)=\ln Z-\frac3Z(x\ln x+y\ln y),\qquad
g(Q)=-h'(Q)=\frac{\ln(m+d)-\ln(m-d)}{4d}.
$$

At balance use $g=1/(2m)$. The positive series of
$\operatorname{atanh}(d/m)/d$ makes $g$ strictly increasing with
$d^2$, so $h$ is strictly concave. The
[surface integral](../../../../../../../../../../../../../../../../experiments/tidal_shape/reply_area/three/SURFACE.md#why-the-curved-surface-shrinks)
gives $A_Q>0$ and $A_{QQ}<0$. At a reference $X$ with measured
uniformity inside each group, compute

$$\eta_X=\frac{g(Q_X)}{A_Q(Q_X,V)}.$$

The two tangent inequalities now give, for **every** allowed
comparison at this volume,

$$
H+\eta_X A\ \le\ h(Q)+\eta_X A(Q,V)\
\le\ H_X+\eta_X A_X.
$$

Equality requires $Q=Q_X$ and uniformity within groups. This
discharges the maximum premise for this family in work units.
On a differentiable two-sided path in the family through $X$,
[stationarity](../../../../../../../../../../../../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L37-L52) yields $\dot H+\eta_X\dot A=0$.
The proof extends the algebraic bound to continuous parameters.
The finite openings establish two points and supply no continuous
variation of the law.

## Can one coefficient transfer?

| From the survey | A | B |
|---|---:|---:|
| $V$ | 761/5613 | 761/5613 |
| $Q$ | 4899/5613 | 4915/5613 |
| Boundary in work area units | 6.7228718492 | 6.7311662339 |
| Local gain in nats per work area | 0.2794816517 | 0.2804760922 |

The shortfall from equality on B using A's gain is
$0.00000411850051$ nats. The coefficient from dividing the two
finite changes, $0.2799781925$, lies strictly between the two local
gains. Since $g$ increases while $A_Q$ decreases, one constant
cannot make both references stationary on variations with nonzero
$\dot Q$ through each. The finite ceiling at A transfers to B,
but saturation does not.

Run `python3 -IBS gain.py` for the full signed replay and bounds.
The [surface series](../../../../../../../../../../../../../../../../experiments/tidal_shape/reply_area/three/SURFACE.md#numerical-certificate) uses 128 terms
here. The coefficients of $1-P$ are nonnegative, $P(3/2)>1/7$,
and the omitted series on the unit interval is bounded by
$19(2/3)^{128}$. Logarithms use the positive series for twice
the inverse hyperbolic tangent with a geometric tail. All
comparisons use rational enclosures.

The result needs a specific sampling of local records, a tree
response and a chosen work ellipsoid. The observers' proper
volume and proper area, a transferable gravitational coupling,
the identification with stress and the acceleration of a released
probe remain open.
