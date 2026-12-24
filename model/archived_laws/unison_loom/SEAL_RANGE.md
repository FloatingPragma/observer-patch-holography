# Is a final delivery step a light crossing?

**2b · The measured step is too long for one uniform flight**
under the [clock calibration](SEAL.md) and the localization
of each active transmission. The contact comparisons have a
causal interpretation with waiting. They admit a family of
expanding charts centred on each receiver and also admit
other charts with the same records. The examples below cover
the observed contact order, delivery and final signs. They
leave the propagation of a spacetime field open.

[Trips and inference](seal_trip.py) · [Alternatives and hand readings](seal_trip.json)
· [Charts](seal_wait.py) · [Travel budgets and forecasts](seal_wait.json)
· [Tests](test_seal_clock.py) · [Finite implications](SealClock.lean)

## 1 · Five crossings in one period at observer 0

On L2-8093 the [verified launch](ANSWERS.md) on write 40,
seam 1, sends a double around

$$
0\to16\to32\to48\to64\to0 .
$$

The seam addresses are 1, 0, 2, 3 and 4. In both legal
orders vary the first four opening comparison signs, holding
the other decisions fixed. Just before the final allocation
0 sees the pair (1, 2) in the actual case and (1, 1) in the
other 15 cases. The alternatives are calculations from the
same prefix. Exactly one case occurred.

Assume each crossing requires transmission from the previous
holder, including the partner's information in the final pair.
A joint comparison over an extended region could evade this
interpretation. If the interval between the two events at 0
fits within one calibrated active period and each crossing
costs at least f periods in a common time coordinate, then
$5f\le 1$. Distant clock offsets drop out. This assumes that
the two contacts of 0 really lie in that period. The order
alone gives no duration.

Suppose f is also the uniform flight time for each extra step
of final delivery, with nonnegative additional delay w.
The [full L2 comparison](SEAL.md) gives $u=f+w\ge0.408$
on its stated confidence set. Thus $w/u\ge26/51$, about
51 percent. This constrains an additive decomposition under
these hypotheses. It gives no positive lower limit on f.

## 2a · What did the five travelling hands say?

The same five swaps transport five hands on write 40.
All five signs were minus. The [hand reader](EXCHANGE.md)
uses the earlier measured settings and calibrated transport.

| Origin | Read at | Age | Probability of plus at nominal age |
|---|---|---:|---:|
| 0 | 0 | 1 | 0.02569 |
| 32 | 16 | 11 | 0.33202 |
| 48 | 32 | 7 | 0.05389 |
| 64 | 48 | 7 | 0.19344 |
| 16 | 64 via 0 | 10 | 0.18725 |

The first probability is identical at 0.267104 and 1 periods
to the accuracy shown. The reflected phase
$2\arg C/(\pi/6)-1$ modulo 12 gives that second solution.
One sign could not resolve even these two exposures.

For the remaining four hands the [terminal test](exchange.py)
with the [coefficient bounds](exchange_calibration.json)
excludes any shortening of the final period **if the exact
conditional probabilities must agree**. Use the same proper
frequency at rest and in motion, with rest until this period
and fixed pulse operations. Let the end times be the label
plus an arbitrary fixed offset at each home in a comoving
chart. Each final proper duration is at least one and at
most one plus the destination offset minus the origin offset.
Sum around the four hands. Offsets cancel, so all four
durations equal one.

In the [proper time inequality](EXCHANGE.md) equality leaves
no travel between separated stations. The path from 16 to
64 also visits 0. Hence all five locations must coincide
if those hands are continuous clocks passing through the
named stations. A detour of the returning hand at coincident
stations can still shorten its exposure. Its alias supplies
no evidence of positive separation. This argument concerns
equality of response laws. Five sampled minuses cannot
establish that equality.

## Could expansion explain the difference?

Allow a common nondecreasing scale as a function of age
since the same preparation in different histories. This
comparison supplies synchronization of active periods within
each history and transfers the optical calibration between
histories. It gives no universal origin of time.

On L2-6093 the return from 318 launched at write 153 on
seam 442 contains six successive crossings in write 156

$$
316\to310\to311\to309\to317\to314\to315 .
$$

Home 315 receives the vacancy only for the actual combination
of the six decisions. All other 63 combinations give one.
Both service orders agree. This segment has different
endpoints. Fitting it into one period requires the extra
synchronization hypothesis.

Let $A(t)=\int_0^t c/S(x)\,dx$ be cumulative comoving
light range for scale S. A shared comoving link length L
then satisfies $6L\le A(156)-A(155)$. At any age through
154 an interval of length 1/6 admits at least L, by
nonincreasing optical speed. For the three other L2
settlements start final delivery immediately at active
ends 87, 66 and 44. With immediate forwarding and equal
link lengths even the 23rd flight finishes before age 155.
Induction gives at most 1/6 period per flight. This includes
constant scale and every positive exponential rate.

In this model the last origin reaches a receiver at distance
$D-1$ by a shortest path. Between counts 22 and 23, then 23
and 24, the extra time is the cost of one more flight.
Allow a common arbitrary phase on closing in each history.
Permit the two extra times to vary independently in each
history from zero to B. Test the 960 signs on these three
histories alone, with the same unknown active turn on its
first winding. This relaxes the shape of the expansion
while keeping the within-count timing assumption.

| B in active periods | Lower log gain on refined cells |
|---:|---:|
| 0 | 9.620 |
| 1/6 | 5.382 |
| 1/5 | 4.314 |
| 1/4 | 3.318 |
| 1/3 | 1.964 |
| 1/2 | −0.762 |

The preliminary exclusions give at least 5.742. Compare
the smaller bound with $\log 20=2.996$ to the precision
shown. The [likelihood calculation](SEAL.md) excludes
even 1/4 at the nominal threshold. That allows the uniform
delivery length to be 1.5 times the late reference length
at the same calibration. The bound at 1/3 is inconclusive.
The controls reuse inspected data. A changed clock rate,
a different age or geometry in each history, variation of
lengths within a count or a wait before forwarding can all
break the inference.

## What if a relay can wait?

Use [separate send and receive instants](ANSWER_CLOCK.md)
in each ordered stage of an active period. With K stages,
stage j sends at $(j+1/4)/K$ and admits the response at
$(j+3/4)/K$ counting from zero. During delivery, send at
each boundary and use the incoming records at the next
boundary. The receiver waits out any slack. Every local
seal then has the original count, hence the original
conditional sign law for the final hand.

Supply unit light speed and initial radius 0.01. Place 0
at the origin and all other homes on their supplied unit
bearings times this radius. Recentring at any i subtracts
its position from all positions. This preserves pairwise
separations and the timing test. Distances on a common
comoving slice scale as $\exp(ht)$ in the flat de Sitter
example. At $h=0$ they are constant. As a control also
place all the homes on a line, with 0 and 16 at opposite
ends 0.01 apart.

The [calculation](seal_wait.py) checks all 480 edges on
every active and delivery write in every L2 history.
Even at $h=0.001$ the smallest available wait exceeds
0.022 periods during repair and 0.987 during delivery.
A direct bound is $0.02<\exp(-0.001\cdot189)/(2\cdot15)$.
The maximum diameter fits in the shortest slot. Shrinking
all distances preserves feasibility.

This is a timing construction. The choice of bearings,
radius, synchronization, buffering and expansion is supplied.
It treats the hand as a local instrument with transport
operations, without identifying its internal phase with
proper time along a trajectory between sites. It gives
no dynamics for other field measurements and establishes
neither a unique dimension nor a gravitational response.

## What could distinguish the two examples?

Give 0 an immediate reflection at 16, with a known local
turnaround delay of zero. For comoving distance R the
round-trip duration from t is $2R$ in the steady example
and $-\log(1-2hR\exp(ht))/h$ in the expanding one.
The [two predictions](seal_wait.json) for L2-6093 at
opening and 165 periods later are 0.020000 then 0.020000
versus 0.020000 then 0.023588. Their ratios are 1 and
1.1794. The difference at the later epoch is about 0.00359
periods. Ordinary relay decisions do not implement this
experiment. It needs a calibrated turnaround and enough
local phase resolution to distinguish the two ratios.
The recorded seal sign by itself supplies neither.
