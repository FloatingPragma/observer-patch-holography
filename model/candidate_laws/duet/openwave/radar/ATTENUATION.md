# Can the logarithm of a neutral arrival score give the work range?

**After calibrating inverse-range work on 6→15, the predicted
work on 5→19 is less than $1/18$. The immediate writer gives
$1/12$.** The discrepancy holds for every positive discount
parameter, even if observers combine the log readings across
different parameters with common positive weights.

[Exact checker](attenuation.py) · [Neutral records and work comparison](CONCAVE.md)
· [One measured discount](../calorimeter/CHART.md) · Duet L0

## 2a · Same clock, different range rule

On a blank sphere of singles with upper hands, follow one spare
half to its first receipt at the target. Count each holder's ready
answers after receipt through departure, starting the first holder
at zero. Retain all routes, including stays, with no deadline.
Let $T_i$ be this sum at initial contact distance $i$, with $T_0=0$.
Use the [per-neighbour probability](../HOLDER_RATE.md)
$\kappa=2\exp[(\sqrt5-3)/32]/165$ on every holder tick. Define

$$
H_i(\lambda)=E[(1+\kappa\lambda)^{-T_i}],\qquad
L_i(\lambda)=-\log H_i(\lambda),\qquad \lambda>0.
$$

The log is taken **after averaging**. The [concave score
test](CONCAVE.md) took a score before averaging. Here the proposed
range $R_i$ is any one $L_i$, or a nonzero positive mixture of
these $L_i$ with finite readings and the same weights on all shells.
This permits arbitrary positive scaling. The mixture is taken
after the log.

Use the separate [guided writer](../writer/README.md) from 2 to 0.
The calculation sums all 589 simple lists with their tree weights
and uses the signed probe work before face repair. On 6→15 and
5→19 the distances from 0 increase from 1 to 2 and from 2 to 3
respectively. Each probe keeps equal distances from 2. The mean
works are $D_1=8/60$ and $D_2=5/60$. Any common radial contribution
from 2 cancels. Use

$$
\alpha_i=D_i/(1/R_i-1/R_{i+1}).
$$

## 1 · A bound valid at every discount

Let $a_i,b_i$ count neighbours one shell nearer and farther.
On shells 1 through 5 they are $(1,1,1,2,3)$ and $(2,1,1,1,0)$.
The same counts apply about every target on the recovered contacts.
Conditioning on the first tick, including the probability of staying
in the same shell, gives with $U_i=H_{i-1}/H_i$

$$
a_i(U_i-1)=\lambda+b_i(1-1/U_{i+1}).
$$

The outward term vanishes at 5. Back substitution gives $U_i>1$.
Write $(u,v,w)=(U_1-1,U_2-1,U_3-1)$ and
$(A,B,C)=(\log U_1,\log U_2,\log U_3)$.
The rational functions $u-v$, $v-w$ and $19(v+w)-13u$
have nonzero numerators and positive denominators, all with
nonnegative integer coefficients. The checker constructs these
polynomials by exact division. Thus $A>B>C>0$ and concavity of
$\log(1+x)$ gives $B+C\ge (v+w)A/u>13A/19$.
The increment bound $13/19$ is sharp for $(v+w)/u$ as
$\lambda$ decreases to zero.

Each linear inequality in $A,B,C$ also holds for the corresponding
mixture increments $R_1,R_2-R_1,R_3-R_2$. With
$b=(R_2-R_1)/R_1$ and $c=(R_3-R_2)/R_1$ it follows that

$$
\frac{\alpha_2}{\alpha_1}
=\frac{5}{8}(1+b+c)\frac{b}{c}
>\frac{5}{8}\frac{32}{19}=\frac{20}{19}.
$$

**Stronger bound.** The function $25B-17C-6A$ vanishes at zero
and has positive derivative. The checker differentiates by
$d\log U_i/d\lambda=U_i'/U_i$. The denominator has nonnegative
coefficients and a positive constant. All 14 coefficients of the
degree-13 numerator are strictly positive. This gives $17c<25b-6$
for every mixture. Since $0<c<b<1$,

$$
85[b(1+b)-(12/5-b)c]
>85b(1+b)-(12-5b)(25b-6)=210b^2-245b+72>0 .
$$

The quadratic has discriminant $-455$. Consequently
$\alpha_2/\alpha_1>3/2$. Using only $\alpha_1$ for the second
comparison predicts $D_2\,\alpha_1/\alpha_2<1/18$.

## 2b · Held comparison and offset controls

At $\lambda=1$ the exact $H_i$ are $(258,80,31,13,8,6)/258$.
The checker encloses the strength ratio between 1.73987 and
1.73988. The first interval predicts 0.047896 on the second.
The nine archived launches do not establish that precision.

Allow an additional constant on all nonzero ranges. Fitting
2.722780 to the first two intervals makes their strengths agree.
The third comparison, 8→18, then gives a forecast of 0.036379
against $2/60$. This control uses the second work reading in the
calibration.

**An offset plus a mixture fits all four work readings.** Choose
$\lambda=(1/1000,1/100,3/200,100)$ and fit the five nonzero ranges
by solving

$$
 R_i=h+\sum_{j=1}^4 w_j L_i(\lambda_j)=60/m_i,\qquad
 (m_1,\ldots,m_5)=(808,800,795,793,792).
$$

The first inverse range is a choice. The four differences
$(m_i-m_{i+1})/60$ reproduce the four work readings exactly at
unit strength. At 160 bits Arb certifies a positive determinant
and strictly positive coefficients. The offset is about .07256661
and the weights are about .01260605, .01589987, .00766431 and
$5.48912\times10^{-8}$. The proof uses the enclosed solution.
These rounded values are for display.

At co-location every $L_0$ vanishes. Applying the fitted rule there
would give $R_0=h>0$. Keeping $R_0=0$ requires charging the offset
only for distinct homes. The fit consumes **every** work interval,
leaving no independent prediction. The exclusion above assumes
zero offset throughout. Mixing before the logarithm, other clocks
and other laws also remain outside it.

For OW-20 and OW-23 this is a finite test on Duet. It demonstrates
an apparent change in strength from the choice of ruler alone.
Physical range, the electric coupling and intrinsic running remain open.

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.attenuation
~~~
