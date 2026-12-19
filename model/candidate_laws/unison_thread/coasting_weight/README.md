# How much could the action weight vary during 397's return?

**2b · A flat shell coasting outward needs the surface action weight
to vary by a factor greater than 1,713.47 during two writes.** This
is a necessary condition on a proposed reading of the return. No
observer has independently measured that variation. An upper bound of
1,713 on the ratio in proper units would already exclude this reading.
A static curved shell remains compatible with the two timing and action
constraints.

[Measurements](../ring_scale/README.md) · [Geometry and assumptions](../ring_scale/GRAVITY.md)
· [Calculation](check.py) · [Receipt](result.json) · [Finite proof](Weight.lean)

## What was compared

On the [ordinary Thread settlement L3-1643001](../one_write/LARGE.md),
observer 397 compares closes 53 and 55. A vacancy went through 394
to 441 and then via 443, 440, 392, 395 and 394 back to 397. The ordered
transfer words in its sealed delivery identify the path. The return
alone is [ambiguous](../one_write/FORK.md). Observers 394, 397 and
440 have the same active records at their own seals 893, 894 and
892. Their reference clocks advance by $\pi/(6\log 3)$ per active
write. There is no synchronized time reading at 440.

[Paired interventions at 394](../ring_scale/REPLAY.md) give the principal
force and drift coefficients $b_i,d_i$ on labels 54 and 55. The
comparison across preparations uses shared meter errors. It requires
those other histories. The calculator checks the eleven archived arms,
the trip and the angular support bound again. It uses independent
numerical margins $1/3\pm10^{-8}$ on each coefficient. These margins
cover numerical discrepancies on the paired readings. They do not
describe uncertainty in the physical dictionary or alternative phase
turns.

## Conditional model

Keep the [two-leg assumptions](../ring_scale/GRAVITY.md) including
the common angular chart, the lower unit chord $c=0.1365708$ between
the full patches, a causal trip to 440 and back between 397's closes,
and the equilateral action on the same proper intervals. In particular
the transfer of 394's calibrated coefficients to 397's intervals is
assumed. Use a spherical shell in Minkowski space with fixed angular
stations, light speed one and constant positive $u=dR/d\tau_{397}$.
This is proper radial speed, with ordinary speed $u/\sqrt{1+u^2}$.
The static flat shell already fails the two-leg bound.

Let $n=1280$, $\alpha^2=8\pi/(n\sqrt3)$, $r=R/R_0$ and
$\mu=m/(\alpha R_0)$ for the radius at close 53, $R_0$. Write the
three successive radii in these units as $1,x,Y$ and put $y=\sqrt Y$.
Allow positive measurable $m$ with arbitrary variation within each
step. The quantity bounded here is $K=\operatorname{ess\,sup}\mu /
\operatorname{ess\,inf}\mu$ across both steps. An infinite ratio
already satisfies the bound. For finite $K$ let $l,h$ denote the
essential lower and upper endpoints.

The action hypothesis gives, on each interval separately,

$$
 B_i=\int_i \frac{\mu}{r^2}\,dr=k u b_i,\qquad
 D_i=\int_i \frac{dr}{\mu}=k u d_i,\qquad
 k=\sqrt{8\pi\sqrt3/n}.
$$

Both integrals lie in $[q_-u,q_+u]$ with
$q_-=0.06147,\ q_+=0.061472$ after rounding outwards.
Cauchy–Schwarz on each interval gives $\log y\le q_+u$.

For a causal leg between radii with ratio $s\ge1$ the coordinate
time available is $\sqrt{1+u^2}(s-1)/u$ in units of the smaller radius.
Squared displacement is at least $(s-1)^2+s c^2$. Thus
$\log s\ge2\operatorname{asinh}(cu/2)$. Charge both legs, allowing
arbitrary additional waiting. This implies

$$
 \log y\ge2\operatorname{asinh}(cu/2),\qquad y+1/y\ge 2+(cu)^2.
$$

In particular $u>75$. Indeed $2\operatorname{asinh}(cu/2)/u$
decreases by concavity, and at 75 its numerator exceeds
$2\log(75c)>(20/3)\log 2>75q_+$ since $(75c)^3>2^{10}$.

## Charge the cost of both coefficients in each step

Use time variable $t=\log r$ in the first interval and
$t=\log(Y/r)$ running backwards in the second. Denote their lengths
by $L_1=\log x$ and $L_2=\log(Y/x)$. Put $X_1=\mu/r$ and
$X_2=r/\mu$ in these variables. The integrals of $X_i$ and $1/X_i$
are precisely the two costs in that interval, interchanged on the
second. The floors are $X_i\ge l_i e^{-t}$ with $l_1=l$ and $l_2=Y/h$.

Choose $a=1.443$ and let $P_i=\max(1,a l_i)$. Each clipping point
$\log P_i$ lies in its interval since

$$
 a<q_-u\le\int_0^{L_i}\frac{dt}{X_i}\le(e^{L_i}-1)/l_i .
$$

Until $\log P_i$, the quantity $w=aX_i$ is at least $P_i e^{-t}\ge1$
almost everywhere. On that range $w+1/w$ increases with $w$.
Afterwards its lower bound is two. Integrating these two lower
bounds exactly gives

$$
 2L_i+H(P_i)\le\int_0^{L_i}(aX_i+1/(aX_i))\,dt\le S u,\qquad
 H(P)=P-1/P-2\log P,\quad S=(a+1/a)q_+.
$$

For $G=\sqrt{P_1P_2}$,
$H(P_1)+H(P_2)-2H(G)=(P_1+P_2-2G)(1-1/G^2)\ge0$.
Also $G^2\ge a^2Y/K$. Assume $K\le(a/z)^2$ with $z=0.03486$.
Then $G\ge zy>2$ since $y>100$ by the flight bound.
Using monotonicity of $H$ on $[1,\infty)$ now requires

$$
 S u\ge H(zy)+2\log y=zy-\frac{1}{zy}-2\log z.
$$

This is impossible for **every** $u\ge75$. Put $p=(cu)^2$. Since
$y+1/y\ge p+2$, we have $y\ge p+1.99$. Also
$-2\log z\ge6.71263$ by $32z\le1.0017096^{64}$,
$\log t\le t-1$ and $\log 2>0.6931471803$. The last displayed
requirement implies

$$
 [z(p+2)+6.71263-Su]\,(p+1.99)-(z+1/z)\le0 .
$$

But in powers of $v=u-98.55\ge-24$, this quartic has positive
coefficients $w_0,\ldots,w_4$ with $w_0-24w_1>0.035$ and
$w_2-24w_3>0.054$. The calculator checks these inequalities with
rational arithmetic. This proves $K>578402500/337561$ without a
search over speeds, a regularity assumption on $m$, equal durations,
or a choice of where the transfer to 440 falls inside 397's interval.

[Weight.lean](Weight.lean) proves the clipping and pointwise inequalities
and the finite implication from the integrated bounds and flight
inequality, including the logarithm and quartic checks. The change of
variables, integration, clock and flight arguments and physical
interpretation above are separate inputs to the formal result.

## A control close to the bound

For the **reduced two-leg inequalities** take $u=98.55$, $x=y=183.142$,
$l=4.4237653581$, $a_*=1.4422774292$. Use
$\mu(r)=\max(l,r/a_*)$ below $y$ and
$\mu(r)=Y/\mu(Y/r)$ above it. A jump at $y$ is allowed. With
$J=\log(y/(a_* l))$, the first costs are
$l+(J-1)/a_*$ and $a_*(1+J)-1/l$. The second costs interchange.
Direct quadrature in the tests checks both intervals independently.
Each coefficient is within $10^{-8}$ of $1/3$ and the chord limit
exceeds the computed separating-axis bound. This profile gives
$K\simeq1713.925$, leaving less than 0.027% between the certificate
and this numerical control.

The control concerns only the two inequalities using the lower chord,
with no forced intermediate stops. Whether angular endpoints attain
that chord, all eight transfers fit, or a physical action weight
would vary this much are separate questions. The control is an
example in a proposed decoder. It adds no record to the settlement.
An independent scale or a bound on the variation is still needed to
test this coasting interpretation against a static curved one.

## Repeat in the Thread environment

From the repository root, with the [ring records](../ring_scale/view/hashes.json)
and [replay environment](../ring_scale/REPLAY.md), run

~~~sh
d=model/candidate_laws/unison_thread/coasting_weight
python -m model.candidate_laws.unison_thread.coasting_weight.check | cmp - "$d/result.json"
python -m pytest -q "$d"
(cd Lean && lake env lean "../$d/Weight.lean")
~~~
