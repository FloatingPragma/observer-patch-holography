# Measuring the work exponent before testing a charge

**Five ready probabilities at home 15 give a power of two** within
a family of edge costs. They also give one unit of writing per lap.
A third lap tests the result. Its first correction takes the ready
probability from .522635 to .109550. A smooth, strictly convex cost
that agrees through two laps predicts .080149.

[Checker](neutral.py) · [Original rates](relative.json) ·
[Charged comparison](RELATIVE.md) · [Cancellation test](NULL.md)

## 2a · Five readings and three unknowns

On separate copies of the [source preparation](RELATIVE.md), use
one or two laps at 14. After cancellation, match successive approved
questions on face 9 paying 15, with no intervening questions there
or at the other four participants. For each prefix measure 15's
ready probability on its next question of any kind, including
partner waits. The zero-length prefix starts just after preparation.
The upper hand at 15 has one score throughout.

| Laps | Before | After one | After two |
| ---: | ---: | ---: | ---: |
| 1 | .370603369 | .271139217 | |
| 2 | .419948634 | .164454248 | .120317298 |

These five conditional probabilities agree across both writer signs
and both choices of the distant probe. The two rows have different
starting prices. Use ratios within rows.

Assume additive equal edge costs $C|x|^p$ with $C,p>0$, one common
magnitude $v>0$ written per lap on each of the five aligned edges,
and unit corrections in the direction that releases work. On each
of the three paying questions the full decrease goes to 15.
Assume a common positive exponential price slope $\beta$.
Neither the slope, the magnitude nor the exponent is supplied to
the inversion. These hypotheses describe the response family
being tested. [Duet](../../SPEC.md) specifies a particular member.

For each successive pair of rates take $\log(r_{\rm before}/
r_{\rm after})/5$. Call the first row's result $A$, the second
row's two results $B,H$. With $F(x)=|x|^p-|x-1|^p$ and $k=\beta C$,

$$
 (A,B,H)=k\,(F(v), F(2v), F(2v-1)).
$$

The **sum** $B+H$ telescopes to $k(|2v|^p-|2v-2|^p)=2^p A$.
The middle rate on the second row cancels. The readings give
$A=H=.0625$ and $B=.1875$ to numerical precision, hence

$$
 p=\log_2((B+H)/A)=2,\qquad
 v=\frac{3-H/A}{4-2H/A}=1,\qquad k=\frac{A}{2v-1}=.0625 .
$$

The last two inversions use the square branch. More generally,
for any common strictly convex edge cost the unit difference
is strictly increasing, so $H=A$ implies $2v-1=v$ directly.
The payments then give the ratio of the costs above blank at
two and one units. They cannot fix the whole function.

## 1 and 2a · Predicting a third lap

Remove the other circuit and the probe. Open only the opposite signs
at 14 and 13 on blank L0, with 56 reserve halves at 14, 38 elsewhere
and upper hand 4 throughout. Repeat for both signs at 14. Follow
14→19→5→15→10→14 one, two or three times and cancel at 13–14
with setting zero. Keep both ready on every contact and tag 4 on
each new single. The checker takes one positive work branch.
With these inputs the work label cannot change the retained ray.
The five moves on each successive lap cost the travelling sign
5, 15 and 25 halves, leaving eleven after the third lap. The five
halves above the floor also fund the more costly control below.

Measure the same rates as above, including one further approved
face question after the last payout. For $n$ laps and $j$ approvals,
the measured starting probability $r_0$ predicts

$$
 r_j=r_0\exp[-5k(n^2-\max(n-j,0)^2)] .
$$

Both short panels repeat the original rates. At three laps the
predicted and replayed sequence is .522634519, .109550146,
.042900454, .031386642, .031386642. The final question releases
nothing. These are native conditional probabilities with a
selected preparation. No run frequency is inferred.

**Control.** In units of $C$, the alternative cost
$x^2+x^2(x^2-1)(x^2-4)/360$ has second derivative at least
$2-22/360>0$. Its values at 0, 1, 2 and 3 are 0, 1, 4 and 10.
It predicts a decrease of six per edge on the first payment.
Apply its predicted ratio to the measured three-lap $r_0$ to get
.080149. Its own initial rate could already differ.
By contrast $x^2+(1-\cos(2\pi x))/(4\pi^2)$ has second derivative
at least one and agrees at **every integer**. It differs at a
half (.300661 versus .25). No integer panel distinguishes it.

## Resolution and scope

Allow each of the five original rates an absolute error of .001.
Taking the adverse endpoints of each log ratio gives conservative
bounds $1.958<p<2.043$, $.967<v<1.077$ and $.0526<k<.0684$.
This is a sensitivity calculation. It assumes no sampling precision.

For the latter bounds let $q=H/A$, so $v>3/4$ by $H>0$.
For $v\le1$, $F(x)/x^p$ increases on $(1/2,1]$, giving
$q\le(2-1/v)^p$. For $v\ge1$, compare the integrands of
$F(x)=p\int_0^1(x-t)^{p-1}\,dt$ at $2v-1$ and $v$. This gives
$q\ge(2-1/v)^{p-1}$. Use the lower bound on $p$ in each inequality,
then bound $k=A/F(v)$.

This measures a work dependence and a dimensionless price response.
Its numerical agreement with the [moving clock](THROUGH.md) alone
cannot identify either sign's rest energy, its proper time or a
matter wavelength.
