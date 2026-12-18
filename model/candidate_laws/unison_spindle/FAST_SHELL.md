# Which clocks can an echo distinguish?

**At home 43, a prompt light echo from 319 should take more
than four periods on the ordinary clock branch. Every faster
branch surviving the same active comparison predicts less
than 0.051 periods.** The archives contain no such echo.

**Even if the stationary rate were known**, two routes through
the [same fast timetable](WINDING.md) differ by 42.57% of
one home period per active write. The stationary clocks and
their direct light travel times agree exactly. The probability
of any decision using all 11,763 recorded signs differs by less than
0.00000215 under the conditional measurement law. This second
ambiguity needs a measurement along the path.

[The event at write 62](SHELL.md) · [Calculation](fast_shell.py)
· [Checks](test_fast_shell.py) · [Integer bounds](FastShell.lean)

## 2a · What the signs permit

Use the [Spindle deliveries](manifest.json) with the
[recorded settings](FREE_TURNS.md#2a--what-the-receivers-compare).
Observers 0 and 319 compare the same 7,425 active signs through
write 52 or the earlier stop. Retain the supplied ratio
$\rho=(3+\sqrt5)/2$ of the two hand frequencies. As in the
[profile](profile.json), consider a common low angular rate
$x=2\pi n+f$ per shell period with nonnegative integer n and
$0\le f<2\pi$. Keep the turns at the openings in this first test.

At $n=55$ and $f=0.5489733744645738$ the ordinary log likelihood
minus the candidate log likelihood is smaller than $\log20$
on each history and on the pooled signs. The setting was chosen
using the pooled data. This illustrates compatibility.

| History | Log difference |
|---|---:|
| L2-6093 | −1.053 |
| L2-7093 | 0.462 |
| L2-8093 | 1.746 |
| L2-9093 | −0.169 |
| Pooled | 0.986 |

This score concerns the active signs only. Below, a different
rate permits continuous motion and covers the terminal signs.

## 2b · An echo with two disjoint arrival windows

Keep the [static shell assumptions](SHELL.md#what-does-the-reconstruction-borrow).
Write P for one proper period at the shell, R for the curvature
radius and r for the areal radius. Assume

$$
\kappa=2\pi x/\log3,\quad
a=r/P=\sqrt{320\cdot6\sqrt3/(16\pi\cdot9p)},\quad
\sinh\chi=\kappa a.
$$

Here p is the gauge product and $\chi$ the optical radius in
units of R. A static shell clock advances P in central time
$\kappa R$. The [light return](SHELL.md#one-source-three-questions)
between two stationary shell points at unit chord d takes

$$
E(d)=4\operatorname{asinh}(\kappa a d/2)/\kappa
$$

periods including both legs, before turnaround. This increases
with d and a and decreases with positive $\kappa$ by strict
concavity of asinh on the positive axis.

**Ordinary branch.** The [comparison at 62](remote.py) checks
the entire triangles 43 and 319. It gives $d>1.0046$.
Within the [hand](profile.json) and [loop](spacing.json)
envelopes on L2-6093, $x<0.537277$ on branch zero and
$p<0.150463$. Hence $E(d)/4>1.0003$. This is precisely
the one-source obstruction, expressed as a return reading.

**Every other branch.** Keep the [loop scan](SPACING.md)
on $0\le p\le2/3$ with its preparation, noise model and
calibration. Its envelope gives $p>0.07716$. For any
$n\ge1$ this gives $E(2)<0.730$. The separate active
[sign comparison](profile.py) on this history rules out
$n=1,\ldots,20$ at its stated threshold. For $n\ge21$ use
$\kappa\ge84\pi^2/\log3$ to obtain $E(2)<0.051$. This
bound also covers every n beyond the numerical scan.
The code uses 160-bit interval arithmetic after taking the
rounded empirical endpoints. The two likelihood profiles
retain their separate numerical and statistical assumptions.

**A local test.** On a replica send a tagged signal from 43
at its own boundary and reflect immediately at 319. Keep the
two endpoints fixed. Let 43 record the first return and both
homes compare the tag and turnaround log. If all extra delay
including detection totals at most 0.9 periods and the direct
channel is reliable, every surviving fast clock gives a return
before the next boundary. Every ordinary clock gives a return
after the fourth. A return between those boundaries would
challenge both under these hypotheses. A missing packet in
ordinary delivery cannot supply this comparison. Nor would a
fast clock allow a physical miss after two periods on any
direct shell path under these delay assumptions.

## Same stationary clock, different elapsed times in flight

Use [the 20-slot timetable](WINDING.md#one-timetable-for-every-choice)
on all eight settlements, including the 80-home controls with
receivers 0 and 79. Take the second fast control,
$m=F_{60}=1548008755920$, with $F_0=0,F_1=1$. Both routes
use $X=2\pi(m+1/12)$ in one proper period P, the same
geometry, $p=1/9$, shell locations, start and end events,
radial velocities, contacts, transfers, load and gauge reports,
and consent and delivery schedule. Even the [stationary tests
at fractional periods](WINDING.md#what-would-distinguish-the-clocks)
give the same predictions on these two routes.

**One change during each wait.** A leg from slot i to slot j has
$f=(j-i)/20$. The original route waits at its starting shell
point and then goes through the centre. Set

$$
B=20 F_{52}=659025601980,\qquad
\delta=B/(m+1/12)=0.425724725\ldots
$$

During the first $2\delta fP$ of the wait, as timed by a
stationary shell clock, send the hand out and back along
a great circle at speed $\sqrt3/2$ in the static frame.
It reverses halfway. There is no contact on the excursion.
Keep the remaining wait and the entire radial journey.
Allow ideal steering, with no phase except from elapsed proper
time and the original gates. As with the radial turn itself,
the paths are prescribed. No force law has been inferred.

**Room in every wait.** In units of R the original static
wait is $f\kappa-2\chi\sqrt{1+u^2}$. The
[calculation](fast_shell.py) brackets the radial solution
of the [original equation](WINDING.md#can-the-carried-hand-itself-keep-time)
in $0<u<0.001$ and checks
$2\chi\sqrt{1+0.001^2}<f\kappa/100$ for each type of leg.
Thus over 99% of the assigned time is available and the
excursion uses less than 86%. This includes all hand
itineraries with changes of owner.

The lapse is constant on the excursion and the Lorentz
factor is two. The moving hand loses exactly $\delta f P$
relative to the old wait. This removes $Bf=(j-i)F_{52}$
whole low turns. All triplet actions are unchanged, gate by
gate. The high phase is central on the doublet and can be
summed even across exchanges. The fractions telescope to
one per active write. The original proper time per write
is P, the second is $(1-\delta)P$. Both stay at home during
delivery.

**What is visible?** Write $\phi=(1+\sqrt5)/2$. The
residual high change per active write is
$2\pi\cdot20\phi^{-52}$ in magnitude by the Fibonacci
identity. Let $a_j$ count active writes between reset and
sign j, including the active tail before a seal. The
[affinity calculation](WINDING.md#how-can-two-frequencies-miss-so-many-turns)
bounds total variation between these two joint sign laws by

$$
\pi\cdot20\phi^{-52}\sqrt{\sum_j a_j^2}<0.00000215.
$$

Both measures use the same fixed settings. The
[active counts](compress.py) and an independent count
at each address give $\sum_j a_j^2=6{,}339{,}840$ for 10,163
active and 1,600 terminal signs. The estimate includes
all of them even though only each home's own seal is in
its original inbox. With the [original bound](WINDING.md)
of $2.76\cdot10^{-9}$ to the ordinary model, the second
route also lies within 0.00000216 of that model.

The comparison persists for $n=60,90,120,\ldots$ using
$m=F_n$ and $B=20F_{n-8}$. The indices n give multiples
of 20 by divisibility of Fibonacci numbers at multiples
of 30, also immediate from the addition formula. The
ratio $\delta$ tends to $20\phi^{-8}$ while the residual
tends to zero. For sufficiently large n there is still
room for the excursion. Indeed $\chi=\operatorname{asinh}
(\kappa a)$ grows logarithmically and the lapse is
$O(1/\kappa)$. In the radial equation the surplus at
$u=0$ is negative since $2\chi$ exceeds the ordinary
modular increment. At $u=0.001$ it tends to $0.001\pi$.
Hence no finite panel of the stated signs gives a uniform
separation of these elapsed times over that family.

**A route test at 43.** In a new trial choose a marked arc
from 43 on the L2 shell and the first departure in a write.
The first appointment is at slot 3 or later. Each excursion
therefore reaches arc length at least
$(\sqrt3/2)\delta(3/20)P>0.05P$ from home. A witness on
that arc at $0.05P$ could record a tagged passage and compare
it with 43. The original stationary wait and radial departure
avoid that location. This needs a calibrated arc, a tag
whose identity survives the trial and a detector with known
efficiency and back action. No such detections occur in the
archive. The light echo would test the stationary assignment.
This second experiment would test two paths within it. These
are clock comparisons. Neither assigns a particle species or
measures a rest energy.

## Replay

~~~sh
python -B -m model.candidate_laws.unison_spindle.fast_shell
python -B -m pytest -q model/candidate_laws/unison_spindle/test_fast_shell.py
~~~
