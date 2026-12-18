# Can observers count the turns between their recorded signs?

**2a · Their measurements leave an ambiguity.** On the eight [settled
Spindle histories](manifest.json), the ordinary hand and a control with
832,040 extra turns per write give almost the same predictions.
Even pooling 10,163 active signs and 1,600 private seals, the chance
of any sign-based decision changes by at most **0.513 percentage
points**, conditional on the delivered settings. A second control
makes this difference smaller than three parts per billion.

**2b · The difference matters for travel.** Under the
[proposed conversion to a static de Sitter clock](SHELL.md), the first
fast reading permits a complete timetable for the active contacts
and a continuously ticking hand during travel. The ordinary reading
fails even the one-source test at write 62. The fast construction
assumes an enormous redshift, travel very close to light speed and
deliberate waits. No observer measured these routes. This is a
counterexample to identifying a unique clock from these data.
It gives no reason to adopt the fast reading as the law.

**Even at the same fast rate** two [routes through identical
appointments](FAST_SHELL.md) differ by 42.57% of a home period
in elapsed time per active write. A proposed light echo could
test the stationary rate. Distinguishing the routes would
require an additional comparison in transit.

On the [equal slots below](SHELL_FLIGHT.md), short exposures
challenge continuous free fall between contacts. A
[slight shift of those contacts](SHIFTED_FLIGHT.md) admits both
free and delayed flights with nearly identical sign probabilities.
Home 271 could test for departure when it receives a setting.

[Calculation](winding.py) · [Per-history results and itineraries](winding.json)
· [Independent checks](test_winding.py)

## How can two frequencies miss so many turns?

Use the [same hand and sign apparatus](CLOCK.md). Write
$\phi=(1+\sqrt5)/2$, $\rho=\phi^2$, $x=\pi/6$. For even $n$ the
Fibonacci recurrence gives $\rho F_n=F_{n+2}-\phi^{-n}$. Try a
low angle $X=x+2\pi F_n$ in one proper period $P$. The low phase
is unchanged and the high one differs modulo a turn by
$\delta=-2\pi\phi^{-n}$. The two choices were fixed before scoring.

| n | Extra low turns | Absolute high slip in radians | Bound on change of a decision probability |
|---:|---:|---:|---:|
| 30 | 832,040 | 0.000003378 or less | 0.00513 |
| 60 | 1,548,008,755,920 | 0.000000000001816 or less | 0.00000000276 |

Receivers 0 and 79 on L1, or 0 and 319 on L2, verify the same
active packets after settlement. Hold the settings, load transfers,
loop reports, apertures and detector calibrations fixed. Only the
predicted signs depend on the additional phase. Earlier signs
do not feed back into settings. The current measurement causes
a reset for either result. Each home reads its own seal. Comparing
all seals would require an additional exchange.

On the actual 8,414 active signs through local write 52 or the
earlier stop, the first fast reading gains 0.00041 log units across
the eight histories. On the private seals together it loses 0.00656.
These are likelihoods of recorded results. The probability bound
covers **all** active signs, including those beyond the scored
prefix. Here is the separate argument.

The high phase acts by a scalar on the doublet. It commutes with
all pulses and link transports. After $b$ periods since reset the
squared overlap of the two normalized vectors used to compute sign
probabilities is $1-4w(1-w)\sin^2(b\delta/2)$ for doublet weight
$w$. For the binary detector the affinity (sum of the square roots
of the products of corresponding probabilities) is at least the
absolute overlap by Cauchy–Schwarz in each outcome. The independent
draws conditional on the settings give a product of affinities.
By the [joint deficit inequality](Fringes.lean) and the
[total variation bound](COAST.md),

$$
\mathrm{TV}\le\sqrt{\sum_j\sin^2(b_j\delta/2)}
\le |\delta|\sqrt{\sum_j b_j^2}/2 .
$$

The read mask and exchanges give $\sum b_j^2=9,215,620$ across
the eight spheres. Include the intervals from the last active
reset **through each private seal**, since delivery also advances
the fast hand. Counting reset gaps at each address gives the same
multiset of ages. Both ends of every exchange reset at the end
of that write. Any decision from a smaller inbox, including its
deterministic commitments, obeys the same bound. This result concerns
probabilities under the specified instrument and conditional sign
model. It gives no guarantee about a noisy physical apparatus or
about a simulator's floating point implementation at huge angles.

**Why another fixed list of integer reads cannot settle this.**
On any finite panel with the same calibrated operations the sum
of squared ages is finite. Along $n=30,60,90,\ldots$ the slip
tends to zero, so every decision probability approaches its
ordinary value while the number of turns grows without bound.
Even a finite menu of predetermined rational fractions leaves
this problem. Take a common denominator $D$ and add $D F_n$
low turns. At fraction $m/D$ the low turn gains an integer
$m F_n$ and the high phase error is at most $2\pi m\phi^{-n}$.
For finitely many operations, continuity gives the same conclusion.
This is a limit over alternative rates for a fixed experiment.
Repeated readings can still reject a specified finite list of rates.

## One timetable for every choice

Keep the gauge scale $a=r/P$ from [the shell test](SHELL.md) and
put all homes, seams and corner instruments at stationary addresses
on that shell. Use the corresponding home directions, normalized
seam midpoints and unit corner directions. In horizon units $R=1$,
let $\kappa=2\pi X/\log 3$, $S=\kappa a$, $\chi=\operatorname{asinh}S$,
$N=1/\cosh\chi$, $P=N\kappa$. These assignments are hypotheses.
For L2 and $n=30$, $N$ is about $4.11\times10^{-9}$ and the
central light round trip takes $2\chi/\kappa=0.000001338$ writes.
Using this static chart puts the common centre **away** from the
home clocks. A reconstruction centred on each receiver with shared
proper clocks remains open.

Divide a write into 20 equal static time intervals. This is one
possible alignment for a calculation. No shared clock is recorded.
An instruction or signal can travel between any two shell sites
through the centre in at most $2\chi$ static time.

| Offset | Event allowed in the timetable |
|---:|---|
| 0 | Previous home reports available, begin the next legs |
| 1 | Seam settings and, on the first write, opening links |
| 2 | Loop readings and gradients from the current links |
| 3–17 | Ordered contacts, followed at each seam by its gain, update and closing report |
| 18 | Final loads and codes available to each home |
| 18–19 | Neighbour exchanges for the common stopping flag |
| 20 | Read, reset if triggered, commit and begin the next interval |

The [reader](winding.py) assigns a seam one layer after its latest
predecessor. The deepest chain has 15 comparisons. Each partner
gets the same appointment. All first openings can reach the loops,
all gradients can reach the seams and all closing reports can
reach the homes. The loop measurement uses the pre-update links.
It commutes in this schedule with the order of load comparisons.
Previous commitments can be copied in parallel. The smallest
subdivision, one of the stopping flag's neighbour exchanges, still
exceeds $2\chi$. After settlement, transmit one neighbour step per
delivery label with the same stationary period until each seal.
This assumes adequate channel capacity, parallel paths, negligible
processing delays and setup before the first active write. It does
not claim the shortest route or measure an actual transmission.

### Can the carried hand itself keep time?

Yes under this construction, with a single elapsed-time rule for
all contact paths. Assume free low angular speed $X/P$, instantaneous
operations in the instrument frames and no boost-dependent rotation.
On a leg from slot $i$ to slot $j$ set $f=(j-i)/20$, and let $I=1$
if $i=0$, zero otherwise. Require the proper time

$$
T=P(2\pi F_n f+Ix)/X.
$$

Both $F_n$ are multiples of 20. Thus each leg makes an integer
number of low turns, with the ordinary low turn added only before
the first contact. Along **every** hand path, including changes
of owner, the fractions telescope to one and exactly one leg
starts at zero. The proper time sums to $P$. The high phases commute
and sum to $\rho X$. The bound above therefore also applies to
these continuously moving hands. This argument does not require
the low turn to commute with the pulses.

To realize that duration wait at the starting shell point and travel
radially in and out through the centre at optical speed $v<1$. Allow
a turn at the centre and at the ends. Set $u=\sqrt{v^{-2}-1}$.
The two radial legs take $2\chi\sqrt{1+u^2}$ in static time. Their
total proper duration is $2u\arctan(S)$ by integrating the lapse
$\operatorname{sech} z$ in optical radius $z$. The required equation is

$$
N(f\kappa-2\chi\sqrt{1+u^2})+2u\arctan S=T .
$$

The [independent test](test_winding.py) uses 192-bit interval
arithmetic to bracket a strictly subluminal speed for each type
of leg, with positive waiting time. It recomputes all actual
exchange paths in another legal order. For the first control,
$1-v$ ranges from about $1.2\times10^{-15}$ to $5.9\times10^{-15}$.
The detours and timing are chosen to reproduce the phase. This is
an existence argument. It establishes neither free fall nor a
natural distribution of paths. The scale here converts total area
only. A local optical interpretation of each link of the gauge
action would require a separate propagation test.

## What would distinguish the clocks?

**An unperformed experiment.** Reset an even home's stationary
hand. Leave it undisturbed by seams and apply its usual binary
projector after half a proper period. Ordinary plus probability
is 0.9334, versus 0.0598 under either control. The extra low turns
halve to integers, while the extra high turns nearly halve to
half-integers. A fixed fractional read still leaves other large
windings possible.

A stronger test uses a fresh, continuously uniform fraction of a stationary
proper period on each trial, independent of the hand. Let $A$ be
the first diagonal entry of the triplet axis projector,
$B=1-A$ and $\operatorname{sinc}(y)=\sin(y)/y$. Averaging the
plus probability of the same detector over that fraction gives

$$
\frac{1+A^2+B^2}{4}+
\frac{AB\operatorname{sinc}(X)+A\operatorname{sinc}(\rho X)
+B\operatorname{sinc}((\rho-1)X)}{2}.
$$

At the ordinary angle this is 0.91435. For **every** $X\ge2\pi$
it is at most 0.45991 by $|\sin y|\le1$. In 32 independent trials
use 22 or more plus signs to select the ordinary side. The binomial
probability of missing that threshold at the ordinary angle is
0.000043 or less. Every tested rate of at least one full turn
per period has probability below 0.00791 of reaching that threshold.
These are design probabilities
averaged over new random settings. They do not cover intermediate
rates, a biased timing device or arbitrary detector changes.

The uniform bound uses a rate fixed before the draws. A finite
grid of available fractions would require a frequency ceiling
or a separate bound on the detector response to fast oscillations.
The unresolved premise is an independently calibrated fraction
of **local elapsed time**. A random number from a seam can specify
a fraction. It cannot certify when that fraction of proper time
has passed. Adding a simulator substep that applies the desired
rotation would supply the answer. The existing records contain
no such timed read. No new data or OpenWave credit is claimed.

## Reproduce

~~~sh
python -B -m model.candidate_laws.unison_spindle.winding
python -B -m pytest -q model/candidate_laws/unison_spindle/test_winding.py
~~~
