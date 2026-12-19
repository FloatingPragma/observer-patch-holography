# Can the owner see the departure?

**Home 271 could tell by checking for the hand when a copy
of the opening arrives.** On the L2-9093 [vacancy
return](CHARGED_FLIGHT.md), use the first departure in write 5.
One proposed route keeps the hand at home. In the other it
has fallen deep inside the shell by that receipt. The archive
has no such presence reading.

**Why this matters.** Move each contact by less than
$5\times10^{-10}$ of an aligned period. Two schedules with
the same shifted appointments, shell, stationary clocks
and communication times then give less than $2\times10^{-12}$
difference in the probability of **any** decision from the
11,763 signs. In one schedule the hand experiences one home
period per active write. On the other it experiences over
$10^{60}$. Both the rate and the precision of the alignment
are extreme. This is a counterexample to identifying elapsed
time uniformly over those hypotheses.

[Calculation](shifted_flight.py) · [Checks](test_shell_flight.py)
· [Integer identities](ShellFlight.lean) · [Equal slots](SHELL_FLIGHT.md)

## 2a · Data and control

Use all eight [Spindle deliveries](manifest.json), LF SHA-256
`ef85f323a14f79bf09aba688bdedbb84afb9e25c174f05976971be1a47210767`.
Observers 0 and 79 on L1 or 0 and 319 on L2 check the active
packets. Each origin records its own last sign. Include those
private seals in the bound even though the two receivers lack
a joint inbox of seals. Pool histories externally. Use the
same conditional sign law and fixed settings as in the
[clock comparison](WINDING.md). This calculation concerns
the ideal signs. A [joint bound](ACTION_CLOCK.md) includes the
angular reports and feedback at one common action.

## 2b · One change to the timetable

Use the [shell and notation](SHELL_FLIGHT.md) there. Let
$b$ be a positive integer and $D=240b+1$. Keep the openings,
loops, reporting times, stopping flags and deliveries unchanged.
Replace only contact slots $3\le j\le17$ by the fractions

$$
t_j=(1+12bj)/D=j/20+(1-j/20)/D.
$$

Keep $t_0=0$ and $t_{20}=1$. Every interval between successive
actions through slot 18 exceeds 0.049. Every pair of partners
meets at the same time and all orders survive. These placements
are supplied to the comparison. The settings specify a contact
order alone.

**An arithmetic property.** Let $m=Dt+20b$ with $t$ an integer.
If the slope in the [geodesic angle](SHELL_FLIGHT.md) is
$A=2\pi(m+1/12)$, each $At_j$ at a contact has residue
$\pi/6$ modulo $2\pi$. Indeed $12m+1=D(12t+1)$.
Thus the first leg gets the ordinary low rotation. All
subsequent legs get zero modulo a turn from the slope.
This works for any sequence of exchanges. The high phase
commutes through all pulses and depends on the summed legs.

## Two finite examples with a common clock

Take $b=10^7$, $M=D F_{300}$ where $F_0=0,F_1=1$, and
$X=2\pi(M+1/12)$. Thus $M$ is divisible by $20D$.
With $\kappa=X/C$, select **one** $m$ per resolution for
all four preparations there. Set

$$
H=\frac{m+1/12}{M+1/12},\qquad a=\frac{\sqrt{H^2-1}}{\kappa},
\qquad d=-B/(2\pi)=CH\log(H^2)/(2\pi).
$$

The [integer search](shifted_flight.py) uses no sign or setting.
Starting from the nominal area radius, first seek an integer
near $d$ whose product with $\rho$ is close to an integer.
Invert the monotone expression for $d$ locally. Seek $m$ in
the required residue class near that solution with $\rho m$
close to an integer. In both searches use the approximation
$F_{153}/F_{151}$ to $\rho$ for the **jump** from a starting
integer. The step sizes 1 and $D$ times the numerator are
invertible modulo the denominator. This proposes integers.
Only the final interval checks enter the argument.

Using 768-bit ball arithmetic, with a second check from $m$
alone at 1,024 bits, the largest absolute angular residues of
$2\pi(d,\rho d,\rho m,\rho M)$ are below $10^{-18}$ radians.
The chosen $a$ differs from $\sqrt{6\sqrt3 N/(16\pi)}$
by less than $10^{-32}$ for $N=80,320$. These tiny offsets
are separate allowances on the two area calibrations. Below
we also treat an exact fixed radius ratio at a single resolution.

**Free fall.** Use a timelike geodesic between every two
appointments. Since $\kappa>2000$ and $f>0.049$, the same
[angular estimate](SHELL_FLIGHT.md) gives a remainder below
$10^{-28}$ per leg. Every path has at most 16 legs per write.
Dividing the angle by $X$ bounds elapsed periods below by
$(m+1/12-16d-1)/(M+1/12)>10^{60}$. A home clock near the
horizon can advance far less than a travelling clock.

**Delayed departure.** In the same geometry take the
[radial route](WINDING.md#can-the-carried-hand-itself-keep-time)
with proper fraction $(Mf+I/12)/(M+1/12)$ on a leg of
fraction $f$, where $I=1$ only on departure from the opening
boundary. All $Mf$ are integers. The fractions sum to one per
write. Put $\chi=\operatorname{asinh}(\kappa a)$. The radial
speed parameter $u$ solves

$$
2H u\arctan(\kappa a)-2\chi\sqrt{1+u^2}=(I-f)\pi/(6C).
$$

The right side lies in $[-3,3]$. The left side is below $-3$
at zero and above 3 at 0.001. Any intervening root works.
The trip takes less than 0.002 periods, leaving a positive
wait. The central light return takes less than 0.001 periods,
shorter than each of the 23 consent windows. Delivery at one
neighbour step per label also fits under the original assumptions
of parallel transmission and negligible processing time.

**All signs.** Compare first to the ordinary opening prescription.
On free paths the low phase error on each leg is at most
$10^{-18}+10^{-28}$. Move all the high phases to the end of
the write. The error there costs at most $10^{-18}$ for the
slope plus $10^{-18}+\rho\,10^{-28}$ per leg. A quiet delivery
period costs at most $10^{-18}$ on either route. There are four
legs per home per active write in aggregate since exchanges
permute the paths. The norm errors telescope through any
settings. Summing over the active legs and high phases thus
costs less than $10\times10^{-18}$ per home write on average.
Couple the binary readings using a common uniform draw at each
address. The chance of any difference is at most the sum of
the individual probability differences. With 120,480 active
home writes and 32,720 quiet periods this costs less than
$1.24\times10^{-12}$. For the delayed route the only error
relative to the ordinary signs is the high residue of $2\pi M$,
below $4\times10^{-53}$ per period. The triangle inequality
gives the claimed bound between the two routes.

## Does fixing the area exactly help?

At any one fixed $a>0$, any fixed integer $b\ge1$ and any finite
set of histories the free route can approach the opening sign
probabilities arbitrarily closely. This argument allows the
positive stationary rate to vary continuously. It does not
require the two resolutions to use the same rate.

For an irrational rotation the hitting times of any open arc
have bounded gaps. A finite set of its positive multiples forms
a net finer than the arc. To see this, pigeonhole multiples into
short intervals, take a nonzero step close to zero modulo a turn
and repeat that step until circling once. Translating this finite
net proves the assertion from any start.

1. Choose arbitrarily large $\kappa$ with $X=C\kappa$ equal
   to $x=\pi/6$ modulo a turn and $\rho X$ close to $\rho x$
   modulo a turn. A small fixed width around each choice keeps
   both delivery angles within any stated tolerance.
2. On the middle half of each window, $|B'|\sim 2Ca\log\kappa$.
   The range grows without bound. Choose $B$ an integer number
   of turns with $\rho B$ close to zero modulo a turn.
   A subinterval of width proportional to $1/\log\kappa$
   keeps both errors small.
3. There $A'\sim2Ca\kappa$, so the available range of $A$
   again grows without bound. Choose $m=Dt+20b$ as above
   with $\rho m$ near an integer. This uses the irrational
   rotation $D\rho$. The low residues are exact, and the high
   phase after each write approaches its ordinary value.

The geodesic remainder vanishes uniformly for these finitely
many positive gaps. The same norm argument finishes the proof.
Taking $b$ arbitrarily large permits arbitrarily small changes
to the appointments. At exactly equal spacing the [statistical
test](SHELL_FLIGHT.md) has a different answer.

## A local test without counting turns

Give home 271 a prompt copy of its first seam setting in
write 5 on a replica of L2-9093. Send it at slot 1 and allow
at most 0.05 periods in total for delivery and sensing.
At receipt check locally for the tagged, freshly reset hand.
The first contact cannot precede 0.15 periods. The delayed
hand waits at home past 0.148. The free one has left.

Even a finite spatial tolerance suffices in this construction.
Write $s$ for static time since departure in units of $R$,
$F$ for the first contact time. Then $s,F-s\ge\kappa/20$.
The free point is $\alpha Y_0+\beta Y_1$ with positive
coefficients. The time and last embedding coordinates give
$w=\beta/\alpha=\sinh s/\sinh(F-s)$. Normalization gives

$$
(\alpha+\beta)^2=(w+1/w+2)/(w+1/w+2Z)
\le 12H^2 e^{-\kappa/10}<1/4 .
$$

Indeed $w,1/w\le2e^{F-\kappa/10}$ and
$Z\ge e^F/(4H^2)$. The free point's areal radius is less than
half the home radius. A reliable local presence test confined
near home therefore separates these two paths. This needs a
tag, a bound on the reporting delay and a detector whose
disturbance is known. A simulator address alone supplies none
of these. The test distinguishes the two specified routes.
It would not select a unique proper time among all routes.

## Reproduce

~~~sh
python -B -m model.candidate_laws.unison_spindle.shifted_flight
python -B -m pytest -q model/candidate_laws/unison_spindle/test_shell_flight.py
~~~
