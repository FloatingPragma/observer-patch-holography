# From the two agendas to a hand prediction

## 1 · What is fixed

Use the [Spindle](../CLOCK.md) and [Loom](../../unison_loom/README.md)
hand preparations, port pulses, exchange, carry and analyzer.
Compare the same measured opening differences and the same three
ordered transaction words per report. The alternative clocks
change the allocation of free advance. Both signs reset a hand.
Triggers, transfers and the later choice of reports are independent
of which sign was received under the specified detector law.
The final law remains open.

The [path reader](paths.py) follows a prepared or freshly reset
hand to a triggered home. Use a hand that stayed or crossed once.
A crossing between sender appointment $j$ and recipient appointment
$k$ includes the first $j$ pulses of the sender and the last $3-k$
pulses of the recipient. The sender must have kept that hand until
the crossing. The recipient must keep it afterwards. Other hands at
those homes may also exchange. Label the four gaps from 0 to 3.
The hand encounters $0,\ldots,j-1$ and then $k,\ldots,3$.

At the first report the carry equals a second pulse in the
crossing direction. On [later reports](later.py) use earlier
transfers and opening contrasts to evolve the links by the
prescribed carry rule. Check the result using the other endpoint's
words, two ways of taking loop derivatives and two matrix
exponentials. These are reconstructions from deliveries. No
recorded link trajectory enters. The [direct reader](check.py)
follows every hand in contact order, evolving without path
selection, and checks the selected predictions.

## 2a · What the signs constrain

Each pulse and carry preserves the triplet and doublet. The
triplet's free turn leaves an axis fixed and multiplies its
orthogonal complement by $\exp(-i\alpha)$. Split these two
components at each encountered gap. The doublet only sees a
scalar phase. For $r$ gaps the [amplitude](phase.py) is

$$
 A = \sum_{S\subseteq\{1,\ldots,r\}} c_S
       \exp\left(-i\sum_{s\in S}\alpha_s\right)
       +c_D\exp(-i\beta).
$$

The coefficients include the test at the receiving home. The
last angle sums all doublet advances. Shifting that advance
between the opening and closing is invisible. This remains true
if many pulses and carries intervene.

**Loss.** Write $Y=1$ for plus. The forecast is $p=|A|^2$.
Use $S(p)=\sum(Y-p)^2$. Retain settings with
$S(p)-S(f)\le\log(1000)/2$ for the fixed ordinary forecast $f$.
The [exponential bound](../surface_recovery/METHOD.md) and its
[one-sign identity](../surface_recovery/Meters.lean) apply to
conditionally independent Bernoulli draws given the settings.
The probability of excluding the true setting under this
assumption is at most 0.001 per specified test. No independence
between arms is needed. The bound is pointwise in the generating
setting. There is no joint 0.001 guarantee for all experiments or
for exploratory selection after seeing signs. The simulations
use seeded draws.

**Enclosure.** Expanding the square of the amplitude gives a
linear combination of cosines, sines and a constant. For a fixed
path class write the loss as $v^T G v$ in those coordinates.
Here $G$ is a Gram matrix after subtracting the answers in the
constant column. At the centre of a box use its tangent, a lower
bound everywhere by positive semidefiniteness. Sum all tangents
before bounding the linear change by the half-width $h$ times
the one-norm of the total gradient in the unknown angles.
For each frequency $w$ also subtract

$$
 \tfrac12 h^2 \|w\|_1^2 \|(2Gv)_{\cos w,\sin w}\|_2 .
$$

This bounds the remainder since the second derivative of the
unit circle has norm one. The [cover](cover.py) discards a box
only when this lower bound exceeds the cutoff plus a numerical
margin of $10^{-7}$. Angles reported independently use
$[-\pi,\pi]$ with endpoints identified. An interval is the hull
of projected surviving boxes. It can contain rejected settings.

For the [slow calibration](scale.py) let the stationary durations
sum to at most $2\pi$. Spindle has rates $1,\rho$ with
$\rho=(3+\sqrt5)/2$. Loom has rates $0,1$. Use the actual gap
sequence of each hand. Permit the same internal gap twice on
reverse paths. In the primary comparison the opening and closing
can be combined on Loom. Project the boxes onto durations and
fractions using lower and upper sums for each part and its
complement. The witnesses are passing centres and the native
setting. The opening-only comparison holds the other gaps at
zero and allows an entire turn.

The two link calculations first exceeded a trial tolerance of
$10^{-10}$ at report 45 in one replay. Keep the entire window.
On the earlier panels require agreement within $10^{-8}$ per
entry and publish the largest discrepancy. On the fresh panel
the initial check at $10^{-8}$ failed at report 48. Keep all
starts, list every excess and charge the largest discrepancy
across that panel against every prediction. A difference
$\delta$ per entry changes a
single carry by at most $5\delta$ in operator norm. For unitary
evolution this changes a probability by at most $10\delta$ and
a difference of squared losses by at most $40\delta$ per hand.
Use at least $10^{-8}$ for $\delta$ on both later and shared tests.
Keep the separate check on direct predictions at $10^{-7}$.
After scoring, check the selected positive placement too.
This compares two numerical predictions. The floating point
calculations have no formal interval certificate.

## 2b · A common event for both partners

For this test assume the two partners meet instantaneously and
all elapsed comparisons are additive in one calibration. Each
appointment is one vertex. Direct an edge from each appointment
to the next at that home. If every gap lies in $[d,p]$, a closed
walk with $m$ forward and $n$ backward steps requires $md\le np$.
The [solver](meetings.py) estimates the smallest ratio by linear
programming. It then verifies an exact integer certificate.
Assign zero initially to each vertex. A forward edge gives the
next vertex a lower bound equal to the current value plus $d$.
The reverse inequality gives the earlier vertex a lower bound
equal to the later value minus $p$. Raise values until all
constraints hold. Every nonnegative solution dominates every
iterate. A tight cycle with $md=np$ rules out any smaller ratio.
Thus the resulting assignment is earliest among the nonnegative
ones at the certified bounds. Its integers are trial coordinates.

Normalize to a span of one and write a meeting's coordinate as
$x+y t$, where $t$ is its normalized value and $x,y\ge0$,
$x+y\le1$. Impose a common start and end for this experiment.
A receiver can follow the hand without a jump at an exchange.
Every sequence traverses one full period. Loom therefore gives
exactly its ordinary distribution. On Spindle the internal
triplet rotations generally change the prediction.

**Continuous placement test.** The [calculation](placement.py)
covers the entire triangle. With $R=\pi/6$, in either coordinate
the sum of absolute derivatives of all gap lengths is at most
two. Subtract half the identity from each triplet projector.
The total removed phase is constant because the lengths sum to
one. The product rule now bounds the order $k$ derivative of
the amplitude by $R^k$, also off the triangle in the unit square
where the turns remain unitary. The squared loss has derivative
bounded by $(4R)^k$, using $|Y-p|\le1$ at order zero.

Interpolate the summed loss at 16 first-kind Chebyshev roots
on each axis. For $N$ readings the one-axis error is at most
$N(4R)^{16}/(16!\,2^{31})$, by the maximum of the monic node
polynomial on the unit interval. The interpolation operator has
norm at most 32 by the discrete cosine coefficients. Add the
two errors with this amplification, and allow for interpolation
of the reference too. On grid squares of side $h$ the true
score is bounded below by the least corner value minus
$N(4R)^2 h^2/4$, by linear interpolation on each axis.
Keep the whole square when it might pass. Test actual grid
points inside the triangle separately with both numerical
allowances subtracted from the cutoff.

## Which fast clocks remain possible?

The [earlier timing tests](../SHIFTED_FLIGHT.md) allow extra
windings. Here they can preserve a shared schedule, even with
Spindle's prescribed irrational rate ratio. Take any finite
collection of these integer assignments and let $B$ be the
largest span. Use the same period $R+2\pi m$ in all of them.
At integer value $j$ place a meeting at

$$ R+2\pi\lfloor m/B\rfloor j . $$

For $m\ge B$ every internal gap is positive. Each hand sees
the usual triplet phase before the first appointment and only
whole extra turns elsewhere. The doublet commutes with every
pulse and carry. The [sum of elapsed intervals](Meetings.lean)
leaves just the excess phase $2\pi(\rho m-n)$ per report.
Start at $(m,n)=(1,3)$ and replace the pair by $(n,3n-m)$.
The signed error is multiplied by $3-\rho$, strictly between
zero and one. The integer $m$ grows without bound.

Between resets a sign probability changes by at most the sum
of those absolute phase errors. This follows by telescoping
unitaries and bounding the change of a projector probability
by the distance of the two unit vectors. Coupling each draw
by the same uniform variate bounds the chance of any different
answer by the sum of those bounds over all draws. That sum
tends to zero on every finite panel. The other readings here
are unchanged. Loom can hide extra integer turns exactly.
These fast assignments have supplied windings. They demonstrate
why a uniform upper bound on physical duration needs an
independent rate or winding observation.
