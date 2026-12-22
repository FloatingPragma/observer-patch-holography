# Can the same relay answer all five times?

**2a · Clock comparison and 2b · shared events on Unison Arc.**
Home 0 sends five signals and receives five replies from home 15.
All take six intervals on the pilot. At most **0.03971 expansion
times per interval** fit a particular reading of this record.
It assumes a comoving relay and a lower bound of three intervals
on the fastest first round trip. Matching the private hand to the
optical modular parameter fails this comparison, including a test
which lets the hand rate vary. A faster light route with unknown
waits fits all five return dates.
Arc is the reference law. The final law has not been found.

[Reader](budget.py) · [Measurements](budget.json) · [Checks](test_budget.py)
· [The second echo argument on Loom](../../../../../candidate_laws/unison_loom/ECHO_BUDGET.md)

## Two sets of dates

Use the active [series](../../series.py) at level 3, seed 4804,
on Unison Arc. The [receivers](../../receive.py) at 0 and 15
verify the settled packets through active record 195. They agree
on the active digest and seal at local records 243 and 240.
The seals enter the check only. Use the first [single launch
calibration](SINGLE.md), seed 1804, on a separate settlement.
Homes 0 and 1279 agree on its active digest. The [calibration
receipt](single.json) binds it to the level 3 pulse in release
20261218-spectra-v1, run manifest SHA-256
6ab1bb7427de80cc02afb685a51916252eeb505e809931b1df8eaef32314a904.

Each home identifies the other's impulses from its own rate
differences and the launches it made. Replaying the original relay
trigger gives exactly the five detections found at 15. Each
schedules a reply at the next opening. Suppressing the last reply
breaks the comparison. The [other bookings](SINGLE.md) include
short runs that stop before any exchange. This calculation uses
the original complete series alone.

| Home 0 pilot at launch | Opening | Home 15 trigger | Reply opening | Home 0 confirmation | Pilot at confirmation |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 77 | 174 | 176 | 177 | 179 | 83 |
| 81 | 178 | 180 | 181 | 183 | 87 |
| 85 | 182 | 184 | 185 | 187 | 91 |
| 89 | 186 | 188 | 189 | 191 | 95 |
| 93 | 190 | 192 | 193 | 195 | 99 |

Launch uses the last completed pilot reading. Confirmation uses
the reading at the end of the indicated write. Both endpoint
dates come from home 0. Active indices align the records. Their
conversion to elapsed time is under test.

## How early could a signal arrive?

Consider opening impulses on the corners of one home and local
rate readings on the other. The relay can use a reading only for
the next opening or later. Exclude prior knowledge of the bit,
shared controllers and messages through other ports. Compare
possible launches after the [allocation](../../../candidate.py)
has been decided, holding the earlier history fixed.

* A launch changes the rate immediately at its own corner. The
  position update and the two successive half kicks can carry it
  one side by the next rate reading. The pin acts locally.
* In exact arithmetic both incoming comparators add the same
  difference to their separate noises. Their order, the transfers
  and the stop are unchanged by this launch. This assumes
  resolved comparisons. It excludes any signalling through a
  change of allocation due to rounding.

Thus a rate response after $k$ lags has support within $k$
sides. From corners 0, 166, 163 to corners 415, 408, 406 the
respective shortest lengths are $(3,3,2)$, $(2,2,1)$, $(2,2,1)$.
A single corner at 166 can reach 406 after one lag. The signed
antennas 166 minus 163 and 415 minus 408 require two lags.
The fitted response in either direction first gives 0.15784
and 0.03987 per unit impulse respectively. A separate calculation
using the supplied side weights checks both coefficients. For
the signed pair the first contribution is the signed sum of
two-side products. There is no diagonal contribution at that lag.

An immediate next-opening reply therefore needs at least
$1+1+1=3$ lags on the wider set of ports and $2+1+2=5$ on
the actual antennas. The first possible return on the wider set
from opening 174 is a rate at 177, after three complete intervals
through 176. The actual confirmation includes the read at 179.
Support gives a necessary delay. Noise can still obscure the first
effect. No shortest path in this calculation measures a distance.

## What the returns imply

Test the expanding flat chart with fixed positive comoving
separation $d$ and unit coordinate speed for light in conformal
time. Normalize the conformal scale at the first launch to one.
Over the observed window suppose the conformal interval between
expansion dates $x$ and $y$ is $e^{-x}-e^{-y}$. Only this finite
window is needed. This is a different hypothesis from the
[round interval clock](INTERVAL.md).

**Flight premise.** Suppose a zero-wait light round trip at the
first send cannot finish before those first three intervals.
This identifies a lower limit from the available rate ports with a
limit on the fastest optical trip. An optical instrument with
different access or instantaneous turnaround might violate it.

Let $A$ be the expansion elapsed over the first three intervals,
$B$ that between first and fifth launch and $C$ that from fifth
launch to confirmation. The first trip bounds the distance from
below. The last bounds it from above, even with arbitrary
nonnegative delays.

$$
 1-e^{-A}\le 2d\le e^{-B}(1-e^{-C})<e^{-B}.
$$

For a constant conversion $\gamma>0$ per pilot interval take
$(A,B,C)=(3,16,6)\gamma$. The last strict inequality with
the lower limit requires $\gamma<0.090051$. Including the
recorded return gives $1\le e^{-16\gamma}(1+e^{-3\gamma})$
after cancellation. The right side decreases strictly, giving
the tighter upper bound 0.039710. The intermediate trips have
more conformal time than the last. All can accommodate the same
distance at the bound with independent waits.

Even without the flight premise the fraction of the first
available interval used by light can be at most $e^{-16\gamma}$
for equal return spans. If the relay must instead use a fixed
proper wait $W$ in expansion units and both legs are luminal,
a send at $x$ would give

$$
 e^{-x}(e^{-W}-e^{-6\gamma})=d(1+e^{-W}).
$$

The outgoing leg subtracts $d$, the wait multiplies the remainder
by $e^{-W}$ and the return subtracts $d$ again. Two distinct
sends already contradict this equality for $d>0$. This last
comparison requires exact endpoint dates and the same comoving
clock convention at the two homes.

## Which hand readings can enter?

The supplied [hand](../../../versions.py) has even-home plus
probability $(1+\cos \theta)/2$ for accumulated angle $\theta$
since preparation or reset. With reference odds three the
relative modular rotation is $u\log 3$. Test the identification
of this $u$ with the optical parameter for which the conformal
scale changes by $e^{-2\pi u}$. The proposed conversion is
$\kappa=2\pi/\log 3=5.7192$ expansion units per radian. Use
nonnegative increments. Neither home 0 nor 15 reads a private
sign during the exchanges.

**Home 0 alone, constant rate.** Take all 17 reads through record
173. The four minus signs follow gaps 5, 17, 25 and 4. Conditional
on the reset schedule, assume independent fresh outcomes and one
angle $\theta$ per interval through the final receipt. For the
observed sign sequence let $Q$ be its probability at the supplied
$\pi/6$, about 0.001275. This reference distribution only
normalizes the test. For any true sequence law $P$ the event
$P(s)<0.01 Q(s)$ has probability at most 0.01 by summing over
sequences $s$. For $\theta\le x$, bound each plus probability by
one and each minus probability after gap $g$ by
$\sin^2(\min(gx,\pi)/2)$. Invert their product at $0.01 Q$.
The resulting lower limit is 0.05233 radians per interval. Thus
$e^{-A}+e^{-B}$ is at most 0.416 at the proposed conversion.
It must exceed one.

**Shared rate that can change at every interval.** Assume
instead that every even home shares the same sequence of
increments at the matched indices. Count only signs read one
write after a reset. For $n_t$ trials at write $t$, maximum $M$
and total minus count $N$ in a fixed window,

$$
 \mathbb{E}N=\sum_t n_t\sin^2(\theta_t/2)
 \le M(\sum_t\theta_t)^2/4.
$$

Markov's inequality gives $2\sqrt{0.02N/M}$ as a lower limit
on the sum of angles with error at most 0.02. Use zero for
an empty window. This uses the conditional means alone.
The first three intervals give 1 minus in 25 with $M=10$.
The first sixteen give 8 in 132 with $M=12$. The two lower
limits are 0.08944 and 0.23094 radians. Together they give
$e^{-A}+e^{-B}\le 0.867$. The required conversion is below
4.661 even allowing arbitrary extra positive turns.

The two overlapping windows cost at most 0.04 together. Both
calculations condition on the read schedule, which ignores the
hand outcomes. They describe repeated measurements under the
specified sign laws. The archived instance uses pseudorandom
draws. These are exploratory checks of published records, with
no allowance for choosing hypotheses after inspection.

## What remains tied

Allow a faster optical route and separate waits. With the
supplied angle and proposed conversion, set $d$ to one quarter
of the smallest of the five conformal budgets. At
$d\simeq3.89\times10^{-22}$ every return fits with a positive
remaining wait. This control fits the two endpoint dates for
each message. The relay's intervening clock remains uncalibrated.
A relay at fixed areal radius, a different gain and a different
relation between the pilot and private hands also remain open.
This test establishes no proper time, expansion rate or mass.

~~~sh
python -B -m model.candidate_laws.unison.round_screen.spectra.identification.budget budget.json
~~~
