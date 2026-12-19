# Can extra turns rescue the direct modular clock?

**The relay hands turn too far for one proposed calibration.**
Use the [return of a field launch](LAUNCH_RETURN.md) in Unison
Spindle. Suppose a write gives the central modular time directly,
and the earliest return is a radial light echo in a static de Sitter
patch. Making the central clock arbitrarily fast cannot fit the
remote signs. At fixed conversion and travel fraction, a longer central
period puts the reflector
farther out and slows its clock. This gives an upper limit on the
angle at the relay. The final law remains open.

**Waiting changes the comparison.** Even giving direct light just
a tenth of the proposed interval leaves a discrepancy in the full
panel. No lower bound on that fraction is measured here. With
enough waiting the proposed conversion can keep all the tested
relay probabilities.

[Sign test](return_redshift.py) · [Lean bound](ReturnRate.lean)
· [Checks](test_launch_return.py) · [Two clock frequencies](CLOCK.md)
· [A survey coordinate as radius](LAUNCH_CLOCK.md)

## 2b · From the central reading to a remote angle

Use the same [eight deliveries and senders](LAUNCH_RETURN.md).
Adopt the following physical identifications for this test.

* A sender represents the centre of a static round de Sitter
  region. It assigns a common central period $P$ to matched
  writes. One of the witnessed relay corners locates a stationary
  home. Treat preparation and response at the indicated labels
  as events at those stations.
* For a relay at depth $d$ take the round trip of $2d$ central
  periods from opening to earliest possible return. Let
  $T=2dP f$ be the time a direct radial light round trip would
  take, with $0<f\le1$. This allows waiting or a slower signal.
  These periods and the division into travel and delay are
  hypotheses on the records.
* Use the calibrated five-level hand with free turn before
  contacts. The central low angle is $\theta\ge0$. Take the
  [direct modular conversion](INBOXES.md) $HP=2\pi\theta/\log 3$,
  where $H=c/R$ and $R$ is the de Sitter radius. The remote
  angle per write is $\alpha=q\theta$, with the local proper
  clock rate $q$. The supplied effective reference is
  proportional to $3^{-G}$.

Eliminate the areal radius between the two [clock and echo
equations](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1829).
This uses the predicted readings within that geometry and requires
no assignment of an angular survey coordinate to a physical radius.

$$
q^2=1-r^2/R^2,\qquad x=HT/2=\operatorname{artanh}(r/R),
\qquad q=1/\cosh x.
$$

Put $b=2\pi/\log 3$. For the direct conversion $x=bdf\theta$.
A partial conversion $HP=\gamma b\theta$ replaces $f$ by
$\gamma f$ everywhere. If $\gamma f\ge F>0$, then for **every**
central angle, including arbitrarily many extra revolutions,

$$
\alpha=\theta/\cosh x\le\frac{0.663}{b\,d\,F}.
$$

Indeed the sixth-order lower polynomial
$1+x^2/2+x^4/24+x^6/720$ for $\cosh x$ is convex. Its tangent
at $6/5$ is $1.508736x+0.000064$. Multiplication by $0.663$
puts this tangent above $x$ for $x\ge0$.
[Lean](ReturnRate.lean) checks the polynomial bound and the
angle implication with the series inequality supplied.
At $F=1$ the first three limits are about 0.116, 0.058 and
0.039 radians. Spindle's ordinary low turn is $\pi/6$.

## 1 · Which hands were near the relays?

Use the deliveries at receivers 0 and 79 on the smaller spheres
or 0 and 319 on the larger ones, with the [manifest and launch
addresses](LAUNCH_RETURN.md). Take every home witnessing at least
one of the selected loops at depths one through three, when the
first possible return fits in the observation window. For a home
with several such corners use the **smallest** eligible depth.
It gives the largest allowed angle, covering every placement
among those corners. The pooled response at a depth leaves the
individual correspondence open. This test assumes it for the
selected hands. Neither a hand answer nor a loop answer chooses
the home.

Follow each hand from preparation or reset to the next active
sign through write 52 or the earlier active stop. Trace the
[exchanges](charged_flight.py) in appointment order. Every
crossing triggers a measurement by the close of its write.
The hand takes all its free turns at its starting home in this
calibration, including the last turn before the first crossing.
Use the actual pulses and transporting links. The sign is
read at the terminal home. Keep a separate group for a vacancy
or double that retains its mark through the read. No particle
name or rest energy is assigned.

There are 3,524 signs starting at 642 home and booking pairs.
Of these, 1,288, 1,126 and 1,110 signs use depths one, two and
three respectively. Even a hand whose itinerary takes several
contacts contributes only one answer.

## 2a · How the signs test a whole range of clocks

For one reading let $p$ be the ordinary predicted plus probability
from the [two-frequency expansion](clock.py). Allow an arbitrary
constant low angle throughout this exposure in the interval from
zero to the cap. The next exposure may choose another angle.
A one-write exposure needs no assumption of constancy across
writes. Keep the high angle at $\rho=(3+\sqrt5)/2$ times the low.

Enclose the plus probabilities in $[l,h]$. When the cap includes
the ordinary angle take a factor of one. Otherwise clip $p$ to
this interval to obtain $u$. Use factors $p/u$ on plus and
$(1-p)/(1-u)$ on minus. For any true conditional probability
$r$ in the interval the expected factor is

$$
1+(r-u)(p-u)/(u(1-u))\le1 .
$$

This is the [binary bound](ReturnRate.lean) on either side of
the interval. Thus the product in order of reading has mean at
most one under every such clock, including mixtures of allowed
angles. The product uses only sign outcomes. It requires the
calibrated resets and conditional detector probabilities.
For the numerical enclosure divide $[0,\pi/6]$ into 512 cells.
Use the exact amplitude polynomial and derivative at each
midpoint. On an exposure of $m$ turns, remove the midpoint of
the free generator spectrum as a common phase. The first and
second derivative norms of the final unit vector are bounded
by $m\rho/2$ and $(m\rho/2)^2$ by the product rule. Hence for
half-width $s$ the probability differs from its linear expansion
by at most $2(sm\rho/2)^2$. Enclose the whole cell including
both endpoints, add $10^{-10}$ for rounding, then take all
cells up to and including the cap. This is a floating point
check of the analytic bounds.

### How many readings would need another explanation?

The table gives lower limits on the number of exceptions within
each group. An exception may give either answer with any probability.
Other readings must retain their conditional bound. For instance,
in the full group at least 149 exposures need a departure at
$F=1$. At $F=0.1$ the lower limit is 12. The data do not say
which exposures, or whether the correction belongs in the
calibration, timing or geometry.

| Exposure | Signs | Log score at 1 | 1 | 1/2 | 1/4 | 1/6 | 1/8 | 1/10 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| All | 3,524 | 426.30 | 149 | 125 | 73 | 41 | 21 | 12 |
| One write | 1,914 | 151.56 | 50 | 37 | 15 | 5 | 0 | 0 |
| Charge retained | 1,268 | 138.82 | 43 | 34 | 17 | 8 | 1 | 0 |
| Charge retained, one write | 1,116 | 79.56 | 24 | 17 | 7 | 1 | 0 | 0 |
| Vacancy retained | 626 | 83.11 | 29 | 24 | 11 | 5 | 0 | 0 |
| Double retained | 642 | 55.71 | 13 | 9 | 3 | 0 | 0 | 0 |
| No crossing | 106 | 17.86 | 6 | 4 | 1 | 0 | 0 | 0 |

For reading $j$ take the larger possible factor $M_j$ over
its two signs. If at most $k$ readings are exceptions, divide
each exceptional factor by its own $M_j$. This bounds its
conditional expectation by one. The choice of exception must
be fixed or made before that sign. Dividing the original product
by the $k$ largest $M_j$ can only reduce it further. Reject
counts whose adjusted log score exceeds $\log(1000)+10^{-6}$.
The adjusted score decreases with $k$. A lower limit exceeding
the true count requires rejection at the true count, so inversion
does not cost a separate test for every count. The nominal joint
error is at most 0.05 across seven groups, six fractions and
eight [return tests](LAUNCH_RETURN.md), by summing 50 tails.
These are retrospective tests on known archives. The allowance
covers this fixed family. Groups overlap and their limits cannot
be added.

### Could the hand respond weakly to the rate change?

Keep the direct conversion at the sender and give light the
full interval. Test a family of instruments that advance by
$\alpha=\theta q^p$ per write at a relay. Equal angular frequency
per unit proper time gives $p=1$. At $p=0$ the hand advances
by the same angle per central period everywhere. Its angular
frequency per unit **local** proper time would vary as $1/q$.
This latter convention differs from the proper clock test.
A modular phase attached to a matched label, as in the
[shell calculation](SHELL.md), need not be a portable clock.

If $p\ge1/n$, then for $x=bd\theta$,

$
bd\alpha=x\cosh^{-p}(x)
\le 2^{1/n} x\exp(-x/n)\le n\,2^{1/n}/e .
$

The first bound uses $\cosh x\ge1$ and $\cosh x\ge e^x/2$.
The last expression follows by maximizing at $x=n$.
For $n=10$ it is less than $6(0.663)$. For $n=16$ it
is less than $10(0.663)$. For both comparisons it suffices
to use $e>2.7$ and $1.073^{10}>2$.

Thus the $1/6$ column also challenges every $p\ge1/10$
on the retained charge exposures, including the one-write
subset. The $1/10$ column challenges every $p\ge1/16$ in
the full panel. These are implications of the **same**
probability enclosures, with no additional trial. At $p=0$
and $\theta=\pi/6$ the ordinary probabilities return exactly
for every home at any radius. The sign data allow this
interpretation. Reading that phase as an intrinsic frequency
of a transported charge would require an independent
comparison of the proper rates.

### A control with positive waiting

Set $\theta=\pi/6+0.001$, keep the direct conversion and choose

$$
f_d=\frac{\operatorname{arcosh}(\theta/(\pi/6))}{b\theta d}.
$$

Each fraction lies strictly between zero and a tenth. Every
selected remote hand then has exactly its ordinary angle,
even before reducing phases modulo whole turns. This is a
solution for the remote rates alone. It gives the same radius
to all these stations and supplies the unused time as delay.
It makes no claim to fit the full network of appointments,
an independent reading at the centre or a physical reflector.
A measurement of the direct fraction on the same station pairs
would decide whether this freedom is available. The response
timing by itself supplies no calibration of proper time.

~~~sh
python -B -m model.candidate_laws.unison_spindle.return_redshift
python -B -m pytest -q model/candidate_laws/unison_spindle/test_launch_return.py
cd Lean
lake env lean ../model/candidate_laws/unison_spindle/ReturnRate.lean
~~~
