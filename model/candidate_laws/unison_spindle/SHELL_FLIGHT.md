# Can a clock fall freely between contacts?

**The exact contact times decide the answer.** On the
[20-slot schedule](WINDING.md) the signs challenge a clock
that follows one timelike geodesic per leg, at any common
rate. The 2,694 signs on paths retaining a load difference
suffice for this comparison. With a common shift of less than
half a billionth of a write, [free flights and delayed
departures](SHIFTED_FLIGHT.md) can have almost identical
sign probabilities. No observer has measured these slot times.

[Flights](shell_flight.py) · [Probability bound](phase_support.py)
· [Checks](test_shell_flight.py) · [Algebra](ShellFlight.lean)

## 2a · What enters the test?

Use the four L2 settlements 6093, 7093, 8093 and 9093 from the
[Spindle release](manifest.json), LF SHA-256
`ef85f323a14f79bf09aba688bdedbb84afb9e25c174f05976971be1a47210767`.
Observers 0 and 319 compare the same deliveries in each run.
Count one copy. Pool runs externally. The two receivers check the
[load words](charged_flight.py), order, opening contrasts and
trigger addresses. From these follow each hand since its last
reset or preparation through all exchanges, pulses and link turns.
Either sign resets the hand. Its value has no effect on later
settings. Use independent ideal draws conditional on these settings.

Keep active writes through 52 or the earlier stop. Use the 5,282
of 7,425 signs whose exposure covers at most three writes. This
limits the polynomial degree below. An exposure of age $r$ starts
at the opening boundary and finishes $r$ writes later. An exchange
can change the number $n$ of legs. The charged subset starts and
ends with the same vacancy or double. A strict repair consumes
the charge. A single cannot acquire a charge while following the
hand through the swaps. An individual sign need not have a
reciprocal partner among the retained signs.

## 2b · From a timetable to a detector

Use the [static shell](SHELL.md) and its modular conversion.
Each home, seam and loop instrument is stationary. Let $R$ be
the horizon radius, $P$ one proper period at home and $a$ the
areal radius in periods. Use $3\le a\le12$, covering the four
[loop intervals](SPACING.md) under the stated area calibration.
Set

$$
C=\log(3)/(2\pi),\quad X=C\kappa,\quad
S=a\kappa,\quad H=\sqrt{1+S^2},\quad P=\kappa R/H.
$$

Here $\kappa>0$ is central static duration per aligned write
in units of $R$. Give the hand low rate $X/P$ and high rate
$\rho X/P$ with $\rho=(3+\sqrt5)/2$. Keep the measured kicks
instantaneous in the given frames. A contact can redirect a
hand. Between contacts require free fall without a wait,
additional rotation or boost effect. Each hand returns to a
home at the boundary, including on writes without a trigger.

**Room for messages.** Require the [specified
schedule](winding.py), including 23 successive synchronous
neighbour exchanges in slot 18 to 19. In this protocol each
round carries a fresh flag across every edge. Homes 0 and 64
have direction chord $d>0.16$. Even using $d=0.01$ and $a=3$,
at $\kappa\le750$ the 23 one-way light times in periods total

$$
23\,2\operatorname{asinh}(\kappa ad/2)/\kappa\ \ge\
46\operatorname{asinh}(11.25)/750>0.19.
$$

The delay decreases with rate by concavity. Just 0.05 is
available. This excludes the stipulated schedule there. If
consent can proceed earlier or by some other protocol, the
sign test below covers $\kappa\ge750$ alone.

**One leg.** Put $F=\kappa f$, where $f=\ell/20$ and $\ell$
counts the slots on this leg. The shell positions in the unit
de Sitter hyperboloid are
$(\sinh t,S\mathbf n,\cosh t)/H$ with negative first coordinate
in the inner product. The inner product of the endpoints is

$$
Z=(\cosh F+S^2 c)/H^2,\qquad c=\mathbf n_0\cdot\mathbf n_1 .
$$

For $Z>1$ their connecting future timelike geodesic has proper
length $R\operatorname{acosh} Z$. Indeed in dimensionless
proper time the acceleration is normal and equals the position
by differentiating the unit norm twice. The solution with
initial point $Y$ and unit tangent $V$ is $Y\cosh t+V\sinh t$.
Taking its product with $Y$ gives the formula. Solving for $V$
also gives the positive interpolation between endpoints used
in the [departure test](SHIFTED_FLIGHT.md).

For **all** direction pairs the low angle differs by less than
$\delta=0.00003$ radians from a common affine expression,

$$
CH\operatorname{acosh} Z = Af+B+e,\quad
A=CH\kappa,\quad B=-CH\log(H^2),\quad |e|<\delta .
$$

To see this take $h=\exp(-\kappa/20)$,
$\eta=h^2+2S^2h$ and $v=(2H^2 h/(1-\eta))^2$.
Then $|2ZH^2e^{-F}-1|\le\eta$, $Z^{-2}\le v$ and both
bounds are below $1/2$. In particular $Z>1$. The first
logarithmic error costs at most $2\eta$. The difference of
$\log(2Z)$ and $\operatorname{acosh}Z$ costs at most
$-\log(1-v/2)\le v$ using $\sqrt{1-v}\ge1-v$.
Thus $|e|\le CH(2\eta+v)$. The largest bound occurs at
$a=12,\kappa=750$. The terms decrease there and beyond
since the logarithmic derivatives of $H,S$ are at most
$1/\kappa$, the powers total at most five and the exponential
decreases at rate at least $1/20$. Interval arithmetic gives
less than $0.00002639$.

## How can two angles test every rate?

Use $x=A/20$ and $y=B$ modulo a full turn. The triplet
multiplies the complement of the axis by
$\exp(-i(\ell x+y))$ on a leg, leaving the axis fixed.
Expand through every recorded gate. The projected triplet
amplitude $U_i$ is a polynomial of degrees at most $20r,n$
in $e^{-ix},e^{-iy}$. Both endpoints of an exchange share a
slot, so the lengths always sum to $20r$. The high rotation
commutes with all operations on the doublet. Give each group
$g=(r,n)$ an arbitrary high phase $\phi_g$ in place of
$\rho(20rx+ny)$. For measured doublet coefficient $D_i$ the
enlarged family predicts

$$
P_i=|U_i+D_i e^{-i\phi_g}|^2 .
$$

For the true geodesic the error in probability costs at most
$n_i\rho\delta/2$. Centre each leg's generator by subtracting
$\rho/2$ times the identity, which removes a global phase.
Telescope the operator norm errors through the unitaries.
A projector probability difference is at most the vector
distance for unit vectors by Cauchy-Schwarz on the two outcomes
or the pure-state trace distance.

**Conditional score.** Let $p_i$ be the opening prescription's
plus probability. Choose $0<q_i<1$ by reducing its expected log
loss over mixtures of the enlarged family and a half coin.
The optimizer sees settings and $p$ alone. The following bound
applies to any such choice, even with an inexact optimizer.
For plus score $p_i/q_i$, for minus score $(1-p_i)/(1-q_i)$.
With true plus chance $z_i$ the [mean](SplitClock.lean) is
$1+w_i(z_i-q_i)$ with $w_i=(p_i-q_i)/(q_i(1-q_i))$.
The product's conditional expectation is bounded by
$\exp(\sum_i w_i(z_i-q_i))$.

Write $\sum w_iP_i$ as a real polynomial $B_0$ plus
$\sum_g\operatorname{Re}(e^{i\phi_g} B_g)$ using the cross
terms $2U_i\overline{D_i}$. Maximize over the phases at each
of $1024\times256$ grid points by adding $|B_g|$. Between
points interpolate **at fixed phases** before maximizing.
Linear interpolation on an interval of width $d$ costs at
most $d^2/8$ times the second derivative bound. Apply it in
each coordinate using positive weights. Add to the largest
grid value the following allowance over all coefficients,
including group zero,

$$
\frac{\pi^2}2\sum_{g,j,k}|B_{g,j,k}|
\big[(j/1024)^2+(k/256)^2\big].
$$

Subtract $w\cdot q$ and add $10^{-7}\sum|w_i|$ for numerical
error. Call this $M$. The reported log score is the sum of
the observed log factors minus $M+\delta L$, where
$L=(\rho/2)\sum n_i|w_i|$. Under any fixed member the
exponential of this log score has mean at most one. A mixture
over a whole schedule inherits the bound. Thus the chance
of a specified score at least $s$ is at most $e^{-s}$.
The numerical allowance is empirical. Independent five-component
propagation checks the ordinary probabilities and two other
phase pairs at every selected address. No interval proof of
the Fourier computation or detector rounding is assumed.

## What do the records say?

| Settings pooled | Signs | Observed log factors | M | L | Log score |
|---|---:|---:|---:|---:|---:|
| All short exposures | 5,282 | 15.341 | 1.245 | 6,900 | 13.889 |
| Charge survives | 2,694 | 10.254 | 0.524 | 2,899 | 9.642 |
| Vacancy | 1,334 | 4.786 | 0.470 | 1,441 | 4.273 |
| Double | 1,360 | 5.247 | 1.377 | 1,435 | 3.826 |
| Single survives | 2,252 | 3.996 | 1.014 | 3,575 | 2.875 |
| Age one | 3,869 | 6.480 | 0.747 | 3,465 | 5.629 |
| No one-slot leg | 1,025 | 1.620 | 0.169 | 540 | 1.435 |
| Omit 6093 | 4,042 | 10.115 | 1.092 | 5,314 | 8.864 |

The two leading scores remain above $\log 100$ even allowing
0.001 radians per leg in place of $\delta$. With independent
angles per history the four log scores are 4.491, 3.136,
6.986 and **−1.306**. With separate angles for each history
and surviving charge type the eight disjoint panels sum to
7.852. This allows different effective phases for the sign
groups, each fixed throughout an exposure. It does not cover
a rate that changes at intermediate contacts. Rows overlap.
Each comparison is exploratory on reused histories. No
search-wide significance, clock calibration or particle
identification follows.

## Reproduce

~~~sh
python -B -m model.candidate_laws.unison_spindle.shell_flight
python -B -m pytest -q model/candidate_laws/unison_spindle/test_shell_flight.py
~~~
