# What does first arrival predict about signed work?

22 December 2026 · L0 Duet audit · Questions 2a and conditional 2b · OW-20

A neutral arrival score at one positive discount predicts all 11,400
immediate work means with no fitted work data. The prediction is exact in
expectation. The observed arrivals are too few to calibrate a ruler.

**No placement of the twenty homes in flat three-space, a round
three-sphere or hyperbolic three-space gives all the work means by one
inverse geodesic distance.** This result has two alternative premises.
Either the neutral score is strictly decreasing in physical distance, or
the proposed radial work kernel has a common regularized value at zero.
The first route permits arbitrary self responses. Both allow any additive
source and receiver baselines. Independent calibrations of range and
charge are open.

[Check](chart.py) · [Receipt](chart.json). Run
`python -B chart.py`
in this directory. The clock check reuses earlier records. The program reads the
[original pulse](../row_04/README.md)
and the [two timing panels](../HOLDER_RATE.md) with four launches each. It reconstructs
the chart algebra and solves the first-receipt and work equations
independently of the earlier [antipodal test](../RANGE_TEST.md).

## 2a · Timing a neutral half

Use all singles, upper hands, blank links and a single reserve half above
floor at $i$. On each shared payment record both homes' ready counts. From
receipt to departure take the difference on that holder's clock, starting
at zero for the first holder. Add these intervals until the first receipt
at $j$. This gives $T_{ij}$, with the final departure tick included.
It requires no common origin and no sorting of unrelated events. Timing
uses the free pulse, with no paid writer or field probe.

The [ready-tick calculation](../HOLDER_RATE.md) gives probability
$\kappa=2\exp((\sqrt5-3)/32)/165$ per neighbour on the current holder's
next tick. Take $s=1/(1+\kappa)$, fixed before using any work. Write
$H_{ij}=E_i[s^{T_{ij}}]$. First-step conditioning gives

$$
H_{jj}=1,\qquad
4H_{ij}=\sum_{k\sim i}H_{kj}\quad(i\ne j).
$$

Here $H_{ij}=s[(1-3\kappa)H_{ij}+\kappa\sum_{k\sim i}H_{kj}]$.
The first-receipt score includes all refusals via the ready-tick law.
A report still missing at 2,400 holder ticks may be scored zero with
absolute error below $10^{-12}$ per path. The checker verifies all 380
equations using the contact labels on the independently delivered record.
Strict diagonal dominance gives uniqueness.

| Contact steps | Expected score | Nine launches | Model SE of mean |
|---:|---:|---:|---:|
| 1 | 80/258 | .27986 | .03667 |
| 2 | 31/258 | .10971 | .02463 |
| 3 | 13/258 | .04505 | .01842 |
| 4 | 8/258 | .02815 | .01743 |
| 5 | 6/258 | .04246 | .02115 |

The readings pool one old launch at 0 and two sets of launches at
0, 13, 5, 19. All nine completed payments beyond 2,400 ticks. The last
two shell means reverse. Their measured gap differs from prediction by
1.47 model SE. This retrospective panel does not establish exact
distance ties or resolve the last two groups.

For the uncertainty, let $Q_{ij}=E_i[s^{2T_{ij}}]$, obtained by replacing
4 by $5+\kappa$ in the recurrence. At the first of two targets, start a
fresh score to the other. Both directions have the same expected score.
The transform to the first target with discount $s^2$ is the sum of the
two $Q$ columns divided by $1+Q_{jk}$, since it solves the discounted
equations and equals one at either target. Thus

$$
E_i[s^{T_{ij}+T_{ik}}]=H_{jk}(Q_{ij}+Q_{ik})/(1+Q_{jk}).
$$

The model SEs use all within-launch covariances and independent launches,
ignoring the sub-$10^{-12}$ tail per reading. The targets within one
launch are correlated.

## A prediction before choosing a distance

Let $L$ be the contact Laplacian. The rows of $H$ have common sum
$S=132/43$. The first-step equations imply $(I+L)H$ is diagonal and its
row sums are $S$, so

$$
L=SH^{-1}-I.
$$

This equation uses the **values** of the expected arrival scores and a
specified rate calibration. The checker inverts the matrix, verifies
agreement with the independently reported contacts and computes the
static response. The matrix is the law's prediction from transition
probabilities. Nine samples do not provide a measured inverse.

On the [immediate writer experiment](../writer/README.md), a fresh
guided preparation moves the double from $u$ to vacancy $v$ on a
loop-erased free list. A reversible pair of probe settings reads signed
work from the sum of the two bills after cancellation and **before face
repair**. The expected gain at $i$ for oriented probe $i\to j$ is
$U_i-U_j$ where $U=L^+(\delta_v-\delta_u)$. Receiver and source baselines
cancel. The signed kernel in sixtieths, shifted to zero on the diagonal,
is $0,-19,-27,-32,-34,-35$ by shell. The checker verifies the exact
divergence equation for all 380 placements. It also independently sums
all 589 simple lists from 2 to 0 using rooted-tree determinant weights.
These are finite predictions. Earlier guided surveys sample selected
paths only. Relaxing faces during travel can change this observable.

## 2b · Allowing arbitrary positions before fixing the chart

Use shortest pairwise geodesics in a simply connected three-dimensional
space of constant curvature. Suppose one common radial potential,
with a positive gain, supplies the work. A separate additive constant at
each receiver and at each source is harmless. There are two ways to infer
that distances are constant within shells and strictly increase outward.

1. Assume the expected neutral clock score is a strictly decreasing
   function of distance, with the same calibration for every pair. This
   is an extra physical premise. Its shape can remain unknown. Allow a
   separate finite self response at each site in the work experiment.
2. Use just the full work matrix and assume a strictly decreasing radial
   off-site kernel with one common regularized self value. If two kernels
   give equal differences across every edge and every source pair, their
   difference has form $a_i+b_j$ by connectivity. Symmetry of the radial
   and reference kernels gives $a_i-b_i$ constant. The shared diagonal
   gives $a_i+b_i$ constant too, leaving only a global shift. This route
   infers the shell ties without any clock interpretation.

No bearing calibration is supplied. The following rank check **forces**
the same angular matrix as the [earlier chosen triplet](../../geometry/ball.py).
The six shell matrices span precisely the first six powers of contact
adjacency $A$, including the identity, by exact elimination. The spectrum
of $A$ consists of $3,\sqrt5,1,0,-2,-\sqrt5$ with multiplicities
$1,3,5,4,4,3$. Any shell matrix acts as a scalar on each eigenspace.
Write $C$ for the matrix with successive shell entries

$$
1,\sqrt5/3,1/3,-1/3,-\sqrt5/3,-1.
$$

The checker verifies $3C/20$ is the projector for $\sqrt5$ in exact
arithmetic. Every strictly decreasing shell profile has positive
coefficient there. Pair opposite terms, using multiplicities
$1,3,6,6,3,1$. For an increasing profile the coefficient is negative.

In Euclidean space the centred negative half squared-distance matrix is
a Gram matrix of rank at most three. It must therefore use this triplet
alone. In positive curvature $K$ the matrix $\cos(\sqrt K d)$ is an
ordinary Gram matrix in four coordinates. In negative curvature it is
$\cosh(\sqrt{-K} d)$ in four Lorentz coordinates. Each uses the triplet
and can have at most the constant mode left. The unit diagonal forces
the form $(1-z)\mathbf1\mathbf1^T+z C$, with $0<z\le1$ on the sphere
and $z<0$ in hyperbolic space. The flat case corresponds to $z=0$.
Thus for $v=(1-C_{ij})/2$ the only possible distances up to one scale are

$$
g_z(v)=
\begin{cases}
\arcsin\sqrt{zv}/\sqrt z&z>0,\\
\sqrt v&z=0,\\
\operatorname{asinh}\sqrt{-zv}/\sqrt{-z}&z<0.
\end{cases}
$$

This reasoning allows the twenty positions to be chosen from scratch.
It does not derive spatial dimension three. It tests that dimension and
the stated homogeneous geometry.

## Held work away from either centre

Use the same 2 to 0 preparation throughout. Each probe cancels the
contribution of 2. No source centre enters the probe.

| Oriented edge | Steps from 0 | Steps from 2 | Mean signed work |
|---|---|---|---:|
| 6 → 15 | 1 to 2 | 3 to 3 | 8/60 |
| 5 → 19 | 2 to 3 | 2 to 2 | 5/60 |
| 8 → 18 | 3 to 4 | 2 to 2 | 2/60 |
| 14 → 13 | 4 to 5 | 3 to 3 | 1/60 |

All four comparisons are available for 240 placements. Let $D_i$ be
the four successive differences.

The [two-pair work comparison](README.md) tests a different
way to read the same numbers. For $x=e_0-e_2$ and $y=e_j-e_i$ on each
listed probe $i\to j$, the independently inverted clock kernel gives

$$
(x\pm y)^T L^+ (x\pm y)=23/15\mp2D_i.
$$

Here $23/15=9/10+19/30$ is the sum of the two independently predicted
resistances in model units. The receipt lists both forecasts. Recovery
from two cancelled free pairs needs the separate circuit-work subtraction.
The clock calculation alone cannot validate that subtraction.

For **inverse geodesic distance**,
calibrate the scale on $D_3$ and reserve $D_2$.

* At $z\le0$, the magnitude of the derivative of $1/g_z$ in $\log v$
  decreases. In negative curvature it is proportional to
  $t/(\sqrt{1+t^2}\operatorname{asinh}^2t)$ for $t=\sqrt{-zv}$.
  Differentiate and use $\operatorname{asinh} t\le t$. Thus
  $D_2/D_3>\log 2/\log((3+\sqrt5)/4)>2.5741$.
* For $z\ge0$ let $a,b,c$ be $g_z$ at shells 2, 3, 4, respectively.
  The ratio is $(c/a)(b-a)/(c-b)$. The first factor increases with
  $z$ and the second decreases. Indeed the ratio of two successive
  integrands $g'_z(v)=1/(2\sqrt{v(1-zv)})$ at increasing parameters
  is increasing in $v$. Multiply the left-end first factor by the
  right-end second factor on each interval cut at $0,.75,.95,1$.
  The checker bounds the three products below by 2.6967, 2.5909 and
  2.5966, respectively.

The observed-kernel prediction is exactly $5/2$, below both bounds.

Two related radial hypotheses can be checked on the same readings.

* A constant radial flux law gives a kernel proportional to
  $(1-2zv)/\sqrt{v(1-zv)}$. Its negative derivative is proportional to
  $[v(1-zv)]^{-3/2}$. Both successive ratios decrease in $z$ by the
  same ordered-integrand argument. Fitting $D_1/D_2=8/5$ requires
  $z>1/2$ because the ratio at $1/2$ exceeds 1.65059. Holding $D_3$
  out then predicts $D_2/D_3<2.40190$, again inconsistent with $5/2$.
  This checks the radial formula away from a possible antipodal pole.
* On a closed three-sphere use the Green kernel for one unit source
  and a uniform compensating density. Integrating the area-weighted
  flux gives $(\pi-\theta)\cot\theta$ up to scale and shift, where
  $\theta=2\arcsin\sqrt{zv}$. This kernel is finite at the antipode.
  Its negative derivative in $\log v$ is proportional to
  $\int_0^1 t^{1/2}\sqrt{(1-t)/v+zt}\,dt$. To verify, substitute
  $x=\sin^2(\theta/2)$ in the remaining cap volume and then
  $x=1-(1-zv)t$. This derivative strictly decreases with $v$, giving
  the same logarithmic bound as above.

Errors up to .00068 in each listed mean still separate these hypotheses
at exact shell calibration. This is a conservative tolerance on
theoretical contrasts. It gives no error allowance for distorted
distance ties. The held quantities were omitted from calibration in a
retrospective check.

The shell geometry here follows from the two alternative sets of assumptions above. An arbitrary
decreasing radial interpolation through the five flat chord values can
reproduce the off-site work. Unrestricted site-dependent self responses
without a clock-to-distance premise, distributed sources, anisotropy
and inhomogeneous charts remain open. No electric strength, physical
range, light deflection or gravitational attraction follows.
