# When two clock hands cross

**A sender and a receiver can test a clock interpretation
without knowing their relative clock offset.** On L2-6093,
home 64 exchanges hands with observer 0 at its first
appointment of write 3. This is 0's last appointment of
that write. Observer 0 records plus. Can both hands be
ordinary clocks travelling between these homes?

If the three appointments have equal time windows, one
hand has at most two thirds of a period for its final
journey. Across 1,009 such exchanges the signs disagree
with this limit under the common rate and travel assumptions
below. The result leaves open the clock rate between
readings, the motion and the timing of each appointment.

**[A second calibration](APPOINTMENT_CHART.md) fits every
hand probability** in both steady and expanding examples.
It uses extra revolutions and adjusts how the hands depart.
[Freezing the launch speeds](APPOINTMENT_FLIGHT.md)
makes some rates of expansion distinguishable. These
are conditional spacetime tests on Loom. The final law
remains open.

[Plan and corrections](APPOINTMENT_PLAN.md) · [Reader](appointment_clock.py)
· [Sign indices and scores](appointment_clock.json)
· [Checks](test_appointment.py) · [Finite implications](Appointment.lean)

## Replay an exchange

From the repository root with the model dependencies run

~~~sh
python -B -m model.candidate_laws.unison_loom.appointment_view loom-appointments.html
~~~

Open the file locally. The [reader](appointment_view.py)
shows the result recorded at the destination. The [timing
control](appointment_template.html) compares two forecasts
of that outcome. Its lower panel is a proposed measurement.

## 1 · What the partners can verify

Use the [eight complete Loom settlements](manifest.json)
from random initialization. The [archive](https://floatingpragma.ai/experiments/lss202-data.html#data-loom)
has manifest SHA-256
`e3258697510fb6aa50601e39b25d72e198b694b72623e49ffa0cb7fb54b80902`.
Receivers 0 and 79 on L1 or 0 and 319 on L2 verify the
same active commitments. The window construction uses
all eight cases. The sign comparison uses the four L2
histories through 52 active writes or earlier settlement,
the [checked transport window](TRAVEL.md). Each receiver
can repeat its own history's comparison after delivery.
Pooling histories is an external calculation.

Match the three load tuples in local order. At an odd
total with a transfer the hands swap. Select each case
where the hand goes from A's first appointment to B's
third. That hand has no other exchange that write.
The other hand may have arrived from elsewhere. B reads
the selected hand's sign at the close. The [reverse
check](test_travel.py) follows signs back through a second
legal service order. No sign value enters selection.

In 500 of these cases B's second appointment had odd
total. Reverse just that opening decision. It changes the
load B carries to A, and A has no preceding contact in
that write. Both alternatives reach the comparison.
The local example at 64 and 0 belongs to this group.
This establishes an information dependence of the received
tuple on a fresh choice. The alternatives are calculations,
and downstream swaps and signs can change. The physical
localization of the comparison is a separate assumption.

## 2b · How much time is available?

Use a comoving time chart with unit rest period. Use S for
the start of this write at A and F for its end at B. Let
the opposite hand leave B at b and reach A at a. Require
departure during B's last window of width q and arrival
no later than the end of A's first window of width p.
With at least f time for this reverse flight,

$$
F-S=(F-b)-(a-b)+(a-S)\le p+q-f .
$$

The forward hand starts the write at A and ends at B.
In a chart $ds^2=-dt^2+S_{\rm scale}(t)^2 |dx|^2$ its
proper duration u satisfies $u\le F-S$. Neither free
motion nor immediate departure is required. The clocks'
offsets drop out. Equal thirds imply $u\le 2/3$ even if
the reverse leg is instantaneous. A common middle window
m and widths summing to one give $u\le 1-m-f$.

This interpretation assigns physical travel to the clock
hands themselves. Delivering only a label, reading locally,
or allowing a transfer outside the assigned windows changes
the question. The [clock comparison theorem](../../../Lean/Time/ClockComparison.lean)
and [contact counts](RELATIVISTIC_CLOCK.md) identify repeated
matches. They supply no such widths.

## 2a · Which exposures predict the observed signs?

Use the [calibrated analyser](EXCHANGE.md). For each
hand of age a, keep the known resets, measured pulses and
transport. Put $A,C$ for its conditional detector
coefficients. The probability of plus is

$$
P(u)=A+\Re\{C\exp[-i\theta(a-1+u)]\}.
$$

Earlier complete periods are spent at rest. Use a common
proper frequency $\theta$ in radians per period, including
during travel. Conditional on the comparison settings and
itineraries, signs are independent. The [modular reading](MODULAR_CLOCK.md)
converts phase to modular units by dividing by $\log 3$
on the stated reference algebra. Its continuous interpolation
between reads is the issue here.

For example, 0's plus at write 3 has probability 0.82042
under the ordinary full-period reading. On writes 7 and
12 the same direction gives plus and minus, with respective
probabilities 0.40632 and 0.52145 for those outcomes.
Individual signs give little timing precision.

| L2 | Exchanges | Age one | Fresh alternative | Never moved, separate signs | Plus in exchanges |
|---|---:|---:|---:|---:|---:|
| 6093 | 225 | 124 | 120 | 45 | 64 |
| 7093 | 249 | 139 | 126 | 49 | 73 |
| 8093 | 265 | 161 | 128 | 39 | 80 |
| 9093 | 270 | 168 | 126 | 54 | 90 |

At the declared rate $\pi/6$ the log score against the
two-thirds bound is 8.499. At the [L1 rate](CLOCK_FIT.md)
it is 8.419. Independently, the [terminal test](EXCHANGE.md)
finds 862 of the 1,009 settings where shortening the final
period at the same rate anywhere in 0.50–0.55 radians
changes the exact conditional probability. This last
calculation tests the law of the readings. No single
sample determines a probability.

### Can another rate restore the fit?

Allow any one rate in $[0,2\pi]$ across L2. Include the
187 signs of hands that never moved to calibrate the
rate, using $u=1$ for them. Give each travelling hand
its own free $u\in[0,B]$. The nominal threshold for
each specified test is $\log 20\approx2.996$.

| Travelling signs | B | Lower log score |
|---|---:|---:|
| 592 age one | 2/3 | 4.253 |
| 592 age one | 0.725 | 3.193 |
| 500 with fresh alternatives | 2/3 | 3.020 |
| All 1,009 | 2/3 | 4.407 |
| All 1,009 | 0.80 | 3.708 |
| All 1,009 | 0.82 | 3.180 |
| All 1,009 | 0.83 | 2.938 |
| All 1,009 | 1 | −0.346 |

The fresh subset barely clears the threshold. Even allowing
any four exceptions among the full panel, the two-thirds test
gives at least 3.636. The eight-exception test is inconclusive.
With separate rates by settlement the individual comparisons
are also inconclusive. All these tests reuse outcomes.
The threshold is for one fixed comparison, with no correction
for the exploratory programme.

Under the common calibration, the full test puts the maximum
final duration above 0.82 periods at nominal 95% confidence.
It does not identify a particular hand. A common middle
window and a common minimum reverse flight would therefore
require $m+f<0.18$. No lower bound on f follows.

### Could a change of frame matter?

In an expanding chart with moving stations, suppose the
station intervals of proper length at most a third have
coordinate lengths at most $G/3$ each. A travelling clock
can accrue at most the chart time between its endpoints.
Thus equal proper thirds need $G>1.23$ under the same duration
inference. In a unit-lapse flat slicing this requires some
peculiar speed above $0.582c$ during those intervals.

In Minkowski space with inertial stations an offset-free
statement uses their relative Lorentz factor g. Add A's
four-displacement from S to a to B's from b to F.
Subtracting the future causal reverse leg leaves the
forward displacement. The squared proper duration is
therefore at most $p^2+q^2+2gpq$ for proper widths p and
q. Equal thirds and $u>0.82$ require $g>2.0258$ for some
pair, a relative speed above $0.869c$. The [finite inequalities](Appointment.lean)
also allow a varying clock lapse in the first bound.
These comparisons give requirements on moving interpretations,
without measuring a boost.

## How the score is bounded

At each possible true rate form Q from the nominal forecast
of a full period at $\pi/6$. Project Q onto the permitted
interval of plus probabilities at that rate to get b.
Keep the same Q for both fixed-rate alternatives.
Score plus by $Q/b$ and minus by $(1-Q)/(1-b)$.
At any permitted probability p, $(p-b)(Q-b)\le0$.
[Lean](Appointment.lean) checks that the expected score
is at most one. Multiply over distinct signs. Under the
hypothesis the chance that this product exceeds 20 is at
most one in twenty. Minimizing over the unknown rate preserves
this guarantee since the true rate is among those tested.

Use both endpoints and every intervening extremum of the
cosine. Pad probabilities by $10^{-8}$ against the
[coefficient errors](exchange_calibration.json) below
$5\times10^{-11}$. The score is defined at each rate
independently of the grid. Over a rate interval with half
width h the extrema and the projection can move by at most
$|C|ah$ for $B\le1$. Use the largest possible denominator
for each observed outcome. For an exception, allow every
phase and bound the largest expectation of the score.
The expectation is convex in b and linear in p, so the
endpoints suffice. Subtract the largest requested number
of these log penalties. Keep the weakest bound across every
discarded or refined interval. The [checks](test_appointment.py)
compare these numerical bounds with interior evaluations.
They are floating point calculations.
