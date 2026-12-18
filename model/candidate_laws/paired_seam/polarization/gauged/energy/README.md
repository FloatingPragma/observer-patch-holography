# Can three clocks weigh a source at fixed electric flux?

Yes, for a prepared source with a specified interaction. On the
path $0\to16\to12$ the three observers recover four separate
contributions to the energy of the source. They use ratios of
local readings. They can do this even if their instruments run
at different rates and change rates between preparations.

* Reversing all four parities changes the energy by 72 contact
  units at zero electric flux. The [electric cost rule](../lapse/README.md)
  misses the change. Here the far rate divided by the near rate
  moves from about 1.164 to 0.877.
* Moving one colour supplies an electric reference. The observers
  infer 15.9994 to 16.0006 steps for each colour and 23.9991 to
  24.0009 for the charged weak component. They predict the price
  of moving the latter before using its readings.
* A [second instrument](RELEASE.md) compares local returns after
  release without the neutral clock present. The mean gives the
  same weak contribution. The frequencies carrying most of the
  weight give a measurably different answer. A release with both
  spins also misses the original arrival appointment.

There is a [cost to that preparation](COUNTERS.md). In the
normal ordered extension a home sampled near minimum energy
favours counter three. The report repeats the weighing in that
sector and on a weaker coupling that favours two.

A [measured contact pass](settling/README.md) prepares these
two sectors from a local imbalance on the four complete
spheres. In that experiment the receivers keep the filled
background. They [infer the cost](settling/BANK.md) of an
unknown parity change at a neighbour, even after losing the
spin information needed to identify the change.
Allowing [sixteen basis choices](settling/COHERENCE.md) extends
the mean work comparison to every density matrix with one
occupation in each of the ten parity pairs at the source.
In [the charged comparison](settling/ROUTES.md), two external
witnesses identify opposite changes of occupation. Their
readings separate the cost of the material pair from the cost
of two different electric paths between its ends.

The [field interaction](field_clocks/README.md) changes the
law on neighbouring field shares. A comparison of matter
phases then predicts the rate of every circulation on a
monitored face. The neutral clock also predicts the
[material work](field_clocks/WORK.md) in a charged transfer.

These are finite calculations of outcome probabilities. The
experiment weighs a signed change of preparation. An isolated
particle at rest, an electron identification and a relation to
proper time remain open.

~~~sh
python -m model.candidate_laws.paired_seam.polarization.gauged.energy
python -B -W error -m pytest -q model/candidate_laws/paired_seam/polarization/gauged/energy
~~~

The [report](__main__.py) gives preparations, observer addresses,
local contrasts, predictions, controls and SHA-256 digests of the
[wiring](../../../../reciprocal_seam_v5/preparations.json) from
release `20261203-electric-seams-v1`, seed 2026120113. Only the
geometry comes from those spheres. The probabilities come from
the new rule below. There are no archived detector counts or
Collider replays for this construction.

## 1 · What lets the clocks respond?

Suppose two commuting local contributions $a,b$ cost their face
values alone. Require the incremental price of either one to
scale by the same function of the other. Then
$H(a,b)=a+b d(a)=b+a d(b)$. Dividing on the nonzero pairs gives

$$
 \frac{d(a)-1}{a}=\frac{d(b)-1}{b}=-\lambda.
$$

On a product domain this fixes $H=a+b-\lambda ab$ including the
axes. This argument motivates a pair interaction. The extension
to many contributions, the energy reference, range, ordering and
strength are choices.

Use the [cyclic link law](../README.md) with electric charges
$(-1,-1,-1,3,0)$ and unit field prices. Keep the counter uniform
at $+2$. Its preparation is supplied. For component $j$ write
$B_j=Z\otimes T_j+M_j X$ with the spin transport and link shifts
of that law. The [port sum](../../README.md) gives
$M=(8,8,8,12,12)$ in this sector. The parity axes are $X,Y,Z$.
Split the one-body energy as $k_{jx}=\{P_x,B_j\}/2$ where $P_x$
projects on home $x$. This gives each end half the contact term.
Let $F_x$ contain half the electric price of each incident link.
On a sphere include an equal share of each incident face term
$-\beta\cos(2\pi\,{\rm curl}(a)/13)$, subtracting its constant
before coupling. It has zero mean on any electric word.

Put $G=I+{\rm adjacency}/3$ using the retained contacts. In the
sector with one occupation per active component, append the field
as a single further entry $k_{Fx}=F_x$. Change the generator by

$$
 H-H_0=-\lambda\sum_{j<l}\sum_{xy}G_{xy}
                 \frac{\{k_{jx},k_{ly}\}}2,
 \qquad \lambda=1/256.
$$

Here $H_0$ includes the original counter terms. Each product
commutes with the Gauss constraints and component counts because
each factor does. The symmetric ordering keeps the operator
Hermitian when a hop changes the electric cost. The counter
sector stays invariant. Matched empty modes and fixed counter
constants cancel. There is no field square. An extension to more
occupations uses the normal ordered matter square, subtracting
the one-body contraction. The results here use only the displayed
sectors. Ground selection on the earlier rule does not establish
ground selection on this one.

### Moving and held sources

At Level 1 cut out the two contacts from 0 to A (16) and A to C
(12). Keep the diagonal Wilson terms. First select one spin and
rephase the two contacts so their amplitudes $t_{xy}$ are positive.
The net charge vanishes. On this tree incoming minus outgoing
flux equals the local charge modulo 13, fixing both fluxes given
the occupations. The [generator](law.py) acts on all $6^5=7776$
words. It leaves all five occupations mobile. A [second
implementation](multiplet.py) subtracts the contraction in
colour orbit sums. The [tests](test_energy.py) compare its action
on every such word without the pilot and check the zero coupling
limit against the earlier five-component generator.

On [whole spheres](spheres.py) of Levels 1 through 4 use both
spins and every neutral contact. Here the apparatus holds the
four sources in place by switching off their $Z\otimes T_j$
terms and the face term during the exposure. Each starts in an
$X$ eigenmode with fixed flux. The source terms then act by
numbers and the pilot evolves exactly with
$\{\operatorname{diag}(d),B_5\}/2$ for the rates below. The
first slopes agree with a release from the same occupations
since the omitted terms have zero initial mean. Later readings
can differ. This checks the reader at four sizes with the hold
in place. It leaves motion on whole spheres open.

## 2 · What each observer can recover

Write $S_y=F_y+\sum_{j=1}^4 k_{jy}$ and let
$D_x=I-\lambda\sum_y G_{xy}S_y$. The part involving the neutral
fifth occupation is exactly $\sum_x D_x k_{5x}$. The on-site
mixing therefore has coefficient $M_5 D_x$. The contact has
coefficient $t_{xy}(D_x+D_y)/2$. The source can fluctuate and
move. Write $d_x=\langle D_x\rangle$ at preparation.

The observers repeat each launch with their own stable exposure
$h_x$ per tick for that batch. The preparation flag fixes the
start locally. No observer reads $h_x$ or supplies it to the
[reader](reader.py). Measure two contrasts at home $x$.

1. Launch positive $Z$ at $x$. Score $-Y$ on return, zero elsewhere.
   Its initial slope in ticks is $2h_x M_5 d_x$.
2. Launch $(|x\rangle\pm i|y\rangle)/\sqrt2$ in positive $Z$.
   Take half the difference of the two home probabilities. Its
   initial slope is $h_xt_{xy}(d_x+d_y)/2$.

Both follow by differentiating the local payoffs once. Source-only
terms commute with them. On the spheres the apparatus selects a
nonzero spin element of each contact and cancels its phase in the
split launch. Reverse that choice on the return comparison. For
the first contrast average over both input spins. For both
contrasts average over opposite launch parities with opposite
scores. Conjugation by $Y$ negates the held pilot generator and
exchanges the two launches, so the averaged contrasts are odd
even with complex transport. On the real path conjugation alone
gives the odd extensions.

Divide the second slope by half the first. On each edge,

$$
 r_{xy}=\frac{t_{xy}}{2M_5}(1+d_y/d_x),\qquad
 \frac{d_y}{d_x}=\frac{r_{xy}}{r_{yx}},\qquad
 M_5=\frac{t_{xy}}2(1/r_{xy}+1/r_{yx}).
$$

A and C fix the mixing in calibrated transport units. A then
predicts $r_{0A}=(2M_5/t_{0A}-1/r_{A0})^{-1}$. The [comparison](path.py)
opens observer 0's record last and checks both edges. Only ratios
of the $d$ values enter the [source reader](balance.py). They
need reciprocal, equally normalized contacts. No numerical
transport scale enters that part.

There is also a test of replacing $D$ by a classical mean. On
the path let $L_x$ be the coefficient of squared ticks in the
probability of leaving $x$ divided by $(h_xM_5 d_x)^2$. Squaring
the outgoing amplitudes gives

$$
 L_x-\sum_y r_{xy}^2 =
 \frac{\sum_y t_{xy}^2\,{\rm Var}((D_x+D_y)/2)}{(M_5d_x)^2}.
$$

With all four positive at 0 the left side there is between
$3.82$ and $3.99$ times $10^{-7}$. The zero coupling control
includes zero. For $g=(G_0+G_A)/2$ the variance is independently
$4\lambda^2(g_0^2T_{00}^2+(g_0+g_A)^2t_{0A}^2/4)$ by orthogonality
of the four flipped or hopped source orbitals. This rules out
a fixed scalar rate with the same calibrated transport for
this preparation. A fluctuating classical rate remains a rival.

## 3 · Weighing by changes of preparation

The [sequence](experiment.py) uses twelve source settings. In the
first eight, all four occupations start at 0 in $X$ eigenmodes.
Choose a sign row $s$ of a four by four Hadamard matrix or its
negative. All fluxes vanish. Diagonal transport and hops have
zero mean in each of these states. Hence

$$
 d_0=1-\lambda s\cdot M_{1:4},\quad
 d_A=(2+d_0)/3,\quad d_C=1.
$$

At C the pilot has the same initial mean energy for either
preparation. In the absence of the pilot, or with the pilot at C,
all pair energies have the same mean after reversal. The difference
of the full source energies is $2s\cdot M_{1:4}$. Reading $d_0/d_C$
for the two signs gives $\lambda s\cdot M_{1:4}$ by taking half
their difference in reverse order. Multiplication by the transpose
of the sign matrix divided by four separates all four contributions.
The middle rate supplies an independent consistency check.

To find an energy unit move one colour to A and prepare the flux
$-1$ on $0\to A$. Write $u_x$ for $\lambda$ times the initial mean
source energy at $x$ before the pair interaction. Only $u_0,u_A$
can be nonzero. Put $a=d_A/d_C$, $b=d_0/d_C$. Then

$$
 u_0/d_C=1-b,\qquad
 v=u_A/d_C=\tfrac32[1-a-(1-b)/3],\qquad
 d_C=(1+v/3)^{-1}.
$$

The sum of the two opposite-sign $u_0$ readings gives $\lambda f(1)$
since the half electric cost at that end survives reversal. The
two A readings must give the same answer. Divide the four earlier
contributions by the common standard. The absolute sign of charge
is invisible to this even price. The choice of flux sector and the
conversion $f(1)=1/2$ in transport units are supplied.

* Withhold the move of the charged weak occupation. Its electric
  contribution should be the first one times
  $(1-\cos(6\pi/13))/(1-\cos(2\pi/13))$. The predicted and read
  intervals overlap and both contain 0.014996.
  A successful comparison tests the shape of the supplied price.
  It cannot fix the absolute energy of an unobserved background.
* In the global comparison every link charge vanishes. The ratio
  of weak to colour mixing still gives 1.5 but the price standard
  disappears. With $\lambda=0$ even that ratio is unresolved by
  this source instrument.
* Change the five exchanges to $(7,8.5,6.1,10.15,11)$ while keeping
  every clock comparison fixed in form. The reader now encloses
  $(14,17,12.2,20.3)$ steps and pilot mixing 11. Equality of the
  two weak exchanges never enters the inversion.
* At Levels 1 through 4 with the hold, all weak intervals lie
  inside 23.5 to 24.5 steps and include 24. The exchange is a
  property of this prepared sector. Agreement across these sizes
  tests recovery of that quantity. It supplies no flow between
  scales.

## 4 · Resolution and assumptions

Use the [odd and even stencils](../timing/README.md) at the first
15 positive odd and 20 positive even shifts respectively. The
latter apply to the real path's home total alone. The unknown tick
belongs to the short branch. The emitter checks the generator
bound $2h_x\|H\|\le0.30$ on the path or $0.44$ with the hold.
For an expectation of a payoff $O$ on a pure input, the absolute
sum of its spectral coefficients is at most $\|O\|_F$ by
Cauchy-Schwarz in an energy basis. Mixtures and signed contrasts
cost at most the sum weighted by absolute coefficients. The home
payoffs have rank at most 2592 on the path and four with the hold.
Thus the common stencil allowance of four at phase 0.5 covers the
path as well, since
$\sqrt{2592}(\sin(0.30)/\sin(0.5))^{31}<4$.
The even tail starts at power 42.

The Chebyshev propagation uses degree 40. The largest argument is
at most 6.4, giving tail at most
$2\sum_{j>40}3.2^j/j!$ from the real Bessel bound. Direct matrix
evolution checks the contrasts independently. The interval reader
allows twice the specified probability radius for a signed score,
$10^{-12}$ per probability on the path and $10^{-8}$ with the hold.
These are resolution budgets on calculated probabilities. At
such radii direct sampling would be expensive. For $K$ estimated
probabilities and joint failure probability $\alpha$, a sufficient
independent count per setting is
$\lceil\log(2K/\alpha)/(2\epsilon^2)\rceil$.
The [long pilot](RELEASE.md) addresses that cost for timing the
spin transfer alone.

The supplied split phases, local instrument axes, stable ticks
within each batch and preparation work matter. Reversing the
signs exchanges energy with a controller. The protocol reads an
energy difference and makes no assertion of free preparation.
Neither the finite response to a local source nor clock agreement
identifies the metric of an independently ranged volume. That
requires independent clock and motion comparisons on the same
source, including the contribution of the controller.
