# Can gravity or expansion explain the fast return?

**2b.** The contact record puts a strong condition on a proposed
round boundary. A changing radius alone in a comoving flat ball
does not help. In a broader spherical model one can fit the short
timing with **either a flat expanding region or a curved static
region**. They even agree on every ideal angular transit in the
units supplied by the gauge action. Their predictions for repeated
signals on an independent proper clock differ.

This is a test of the placement of the records. It does not
measure a large velocity, expansion, a cosmological constant or
a gravitational force. In particular it does not place a native
observer at a physical boundary by fiat.

[Measured scale](README.md) · [Trip](../one_write/LARGE.md)
· [Numbers](bound.json) · [Calculator](bound.py)
· [Finite algebra](Clock.lean)

## From the two measured steps to one interval

Take A = 397 and B = 440 in the ordinary 1,280-home history. The
identified vacancy goes from A to B and back between A's closes
53 and 55. The [two interventions](../one_write/LARGE.md) change
its arrival. This argument concerns the long route once identified.
The [fork](../one_write/FORK.md) precludes identifying that route
from the return alone. Write 55 at B supplies a reception followed
by a release. Allow arbitrary causal processing in between. There
is no synchronized B clock in this test.

Try the following physical interpretations together.

* Each contact can be localized inside its assigned angular triangle
  on a shell of areal radius $R$. Use the same angular chart across
  the interval. Causal connections inside the ball join the release
  at A to reception at B and the release there to the return at A.
  A clock at the shell brackets both legs. These are assumptions
  about the placement and the clock. A common cause of two reports
  need not implement these two flights.
* Use the [equilateral action](../../unison_spindle/SPACING.md)
  with the same light units for propagation and for the action. For
  $n$ triangular homes the corner degrees sum to $3n$. Assigning
  area proportional to degree makes the degree-six area $8\pi R^2/n$.
  The dual to primal length ratio is $1/\sqrt3$. This identifies
  **total** action area with shell area. There is no claim that
  the projected triangles are individually flat and regular.
* Allow the positive action weight $m$, radius and A's clock rate
  to vary even inside each write. Assume the two measured step
  coefficients are integrals on that **same** proper interval

$$
 b_i={n\over8\pi}\int_i {m\over R^2}\,d\tau_A,\qquad
 d_i={1\over\sqrt3}\int_i {d\tau_A\over m}.
$$

This integrates coefficients of the discrete step. It is an extra
dictionary between the discrete action and a metric. An arbitrary
continuous propagator need not factor this way. Use the principal
phase choice, with its [checks and alternatives](README.md#extra-turns).

Cauchy–Schwarz applied to $\sqrt m/R$ and $1/\sqrt m$ gives

$$
 q_i=\int_i {d\tau_A\over R}
 \le \sqrt{8\pi\sqrt3\,b_i d_i/n},\qquad
 Q=q_{54}+q_{55}<0.122944 .
$$

Here each of $b_i,d_i$ is allowed up to $1/3+10^{-8}$ as a numerical
margin. Equality in the first bound needs $m/R$ constant almost
everywhere in that interval. This bound uses the local calibrations
during the trip. It needs neither a constant lapse nor extrapolation
of the early spacing fit. The separate absolute phase test does use
the earlier preparation.

A [separating axis](../one_write/travel.py) bounds the unit chord
between **any** points of the two angular patches below by
$c=0.1365708$, rounded down. In a metric
$R(\eta)^2(-d\eta^2+d\mathbf x^2)$ with comoving unit shell, $dq=d\eta$.
Each leg costs at least $c$, even on an interior shortcut. The
required $2c$ is more than **2.22** times the available interval.
Growth of the surveyed part of a sky is a separate observation.

## Allow a gravitating, moving shell

Use a regular polar areal chart over the ball and the full interval.
The coordinate $t$ is part of a proposed reconstruction. Units have
$G=c_{\rm light}=1$. Assume positive lapse, no trapped region in
this chart and the two spherical Einstein constraints

$$
 ds^2=-N^2dt^2+dr^2/F+r^2d\Omega^2,\quad F=1-2M/r>0,
 \quad M_r=4\pi r^2\rho,\quad
 (\log N)_r={M+4\pi r^3p_r\over r^2F}.
$$

See [Rein, Rendall and Schaeffer, (1.2–1.3)](https://arxiv.org/pdf/gr-qc/9306020#page=1).
Only the indicated radial equations are assumed. Use the total
density and radial pressure in the local normal frame, including
any vacuum contribution. Assume $\rho\ge0$ and $\rho+p_r\ge0$.
Regularity gives $M(t,0)=0$, so $F\le1$. Subtracting the logarithmic
derivative of $\sqrt F$ yields

$$
 (\log(N/\sqrt F))_r=4\pi r(\rho+p_r)/F\ge0 .
$$

Hence $N(t,r)\le N_R/\sqrt{F_R}$ for $r\le R(t)$ with subscripts
denoting shell values. For a causal curve write $\mathbf x=r\mathbf n$
using its angular unit vector. Its Euclidean coordinate speed is at
most $N$, since $dr^2/F\ge dr^2$. Write $v$ for A's total speed in
the local normal frame. Then $d\tau_A=N_R\sqrt{1-v^2}\,dt$ and
$|R'|\le N_R\sqrt{F_R}\,v$.

Use $d\sigma=X\,dq$, where $X=1/\sqrt{F_R(1-v^2)}$. It follows that

$$
 |d\mathbf x/d\sigma|\le R,\qquad |d\log R/d\sigma|\le1 .
$$

If $M+4\pi r^3p_r\ge0$ throughout, the lapse itself increases
outwards and both bounds hold with just $X=1/\sqrt{1-v^2}$.

For one leg of length $L$ in $\sigma$ put $G_*=\sqrt{R_1R_2}$.
The displacement squared is at least $(R_1-R_2)^2+G_*^2c^2$.
At intermediate $s$, $R\le\min(R_1e^s,R_2e^{L-s})$. The two
bounds cross on the interval because $|\log(R_2/R_1)|\le L$.
Integrating up to and after the crossing gives

$$
 cG_* \le \int_0^L R\,ds
 \le 2G_*e^{L/2}-R_1-R_2
 \le 2G_*(e^{L/2}-1).
$$

Thus, even with reversals of expansion, the **mean** over A's full
interval must satisfy

$$
 {1\over Q}\int X\,dq\ \ge {4\log(1+c/2)\over Q}>2.149 .
$$

This condition charges both legs. Any waiting consumes part of the
same budget. With outward nondecreasing lapse, some speed must
reach at least 0.885 of light speed. A stationary shell observer
fails in that class regardless of the density. With only the two
energy inequalities, a stationary shell and observer need
$2M_R/R\ge0.7974$ somewhere, since then each leg costs at least
$c$ in $\sigma$. For a monotone radius, dividing each leg by the
larger endpoint radius gives the intermediate bound
$L\ge c\sqrt{1-c^2/4}$ by completing the square. All are necessary
conditions. None is a measurement of a source.

## Two interiors with the same normalized delays

The ambiguity has an exact example. Put
$h=-d\eta^2+d\chi^2+\sinh^2\chi\,d\Omega^2$ and fix the shell
at $\chi_0$ with $u=\sinh\chi_0$. Take positive constants $T_0,D$.

* A flat region has $g=T_0^2 e^{2\eta}h$. Indeed
  $T=T_0e^\eta\cosh\chi$ and $r=T_0e^\eta\sinh\chi$ give ordinary
  Minkowski coordinates. The shell coasts at $u/\sqrt{1+u^2}$.
* A static de Sitter region has $g=D^2\operatorname{sech}^2\chi\,h$.
  Set $t=D\eta$, $r=D\tanh\chi$ to recover $F=N^2=1-r^2/D^2$.
  Here $\rho+p_r=0$. See also the
  [optical geometry discussion](https://arxiv.org/abs/0809.1571).

The metrics have identical causal order on the common chart.
This illustrates the role of a separate volume reading in a
[causal set reconstruction](https://arxiv.org/abs/1903.11544).
No embedding of the whole Thread order has been assumed successful.
In both models $dq=d\eta/u$ on the shell. The hyperbolic cosine
law gives $\cosh(\Delta\eta)=1+u^2 c_*^2/2$ for the direct null leg
between directions of chord $c_*$. The spatial geodesic lies in
the ball. Therefore both predict exactly

$$
 \Delta q=2\operatorname{asinh}(u c_*/2)/u .
$$

The measured action steps can also agree. Take $m=\alpha R$,
$\alpha^2=8\pi/(n\sqrt3)$, with each nominal $q_i$ at its upper
bound. This makes $b_i=d_i=1/3$ in both charts. The flat model
requires an evolving weight. An independent law fixing $m$ in
proper units would test this freedom.

For the **two-leg lower bound alone**, both require $u\ge76.7295$.
A flat coasting interpretation needs a radius increase by a factor
above 12,499 over the trip. In the static comparison $F_R$ must
be below 0.000170. For a sufficient example on **all eight legs**
use $u=2082.2648\ldots$. Allow even a trip via the centre on each
leg. That costs at most $2\operatorname{asinh}(u)/u$ in $q$.
The first two legs use at most 0.261 of the first step and the
last six at most 0.782 of the second. There is room for positive
processing times. This fits only the selected timing inequalities.
The extreme parameters are supplied. No fit to the other records
or to astronomical observations is implied.

## How much freedom must the flat explanation use?

The two steps constrain the action weight even if it changes within
each write. For a coasting shell let $R_0,R_1,R_2$ be its radii at
closes 53, 54 and 55 and $s$ the ratio of the first proper duration
to the second. Write $K=\sup m/\inf m$ over both. The radius is
linear in $\tau_A$, so the integral of $1/R^2$ in a step of duration
$P$ equals $P/(R_{\rm start}R_{\rm end})$. The two coefficient
integrals above imply

$$
 {R_2\over R_0}s\le K{b_{54}\over b_{55}},\qquad
 1\le K{d_{55}\over d_{54}}s,\qquad
 {R_2\over R_0}\le K^2 {b_{54}d_{55}\over b_{55}d_{54}} .
$$

The last inequality follows by multiplying and cancelling $s$.
With the measured margins and the coasting growth bound it requires
**$K>111.8$**. This excludes a constant weight in that flat reading.
The result holds without imposing $m=\alpha R$ or equal proper
durations. It applies to outward inertial radial motion with fixed
angular stations. It does not exclude general accelerated motion.

There is also a simple exact case. With constant $m$, the ratio
$b_i/d_i$ is proportional to the proper-time average of $1/R^2$.
If the two ratios agree exactly and $R$ is continuous and monotone,
both averages must equal the intervening endpoint value. Hence the
radius is constant. This exact premise is stronger than approximate
agreement at two measured steps. The [gauge paper](../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex)
allows independent weights. A lifetime bound on the physical surface
weight is a separate hypothesis.

## Which scale is still free?

The ambiguity extends beyond this pair of examples. Under a
positive conformal factor $f$ on the proposed shell, transform

$$
 (d\tau_A,R,m)\longmapsto
 (f\,d\tau_A,fR,fm).
$$

The integrands of **both** calibrated steps and $dq$ are unchanged
point by point. The null order also stays fixed when the interior
metric is rescaled by $f^2$ with a regular positive extension.
The angle and charge data in the discrete forecast remain the same.
A hand phase measured per write does not break the equivalence if
its proposed frequency per proper time is free to scale as $1/f$.
These are equivalent readings under the given dictionary. A further
field equation, independently calibrated massive clock, or bound
on $m$ need not respect this rescaling.

For this reason a second phase or a better angular fit alone
cannot select the physical conformal factor. The
[OPH count-clock theorem](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
(§ *Count clocks read proper time*) would give an independent
ratio with a common event weight and a validated approximation
of timelike diamond volumes. The [two proposed counts](../nested_volume/README.md)
do not meet that hypothesis. In particular on the previous-version
order the strict interval at 397 between successive closes has
no event inside it. Assigning the two tips the same weight on
every step cannot validate a volume approximation.

## A measurement that would separate them

Send two direct pulses at fixed directions along the same path.
The arrival and emission intervals in $\eta$ are equal. On clocks
independently calibrated to proper time their interval ratio is
**one** for static stations and **$\exp(u\Delta q)$** for expanding
coasting stations. For the specified patches the latter is above
111.8 even at the limiting two-leg bound. In write counts alone,
a tick scaling with $R$ could make both ratios one. The present
record has no identified pair of direct pulses with this independent
calibration. It contains a routed transfer, with free processing
time. The [two clock hands](../paired_clock/README.md) alone do
not provide that comparison.

[Clock.lean](Clock.lean) checks the finite action inequality under
joining pieces, the radial sign algebra, endpoint and integrated
envelope algebra, the coasting weight bound, a weakened numerical threshold and the different
interval predictions. The integrals and changes of chart above are
ordinary mathematical derivations. The proof does not derive Einstein's
equations from the repair. The [OPH stationarity and area steps](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
still need a measured source, a fixed-volume comparison and an
independent response for that same source. A successful discrimination
of paths addresses only one part of this problem.
