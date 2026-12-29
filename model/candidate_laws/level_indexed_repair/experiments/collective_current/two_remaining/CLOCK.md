# Two intervals of three receipts at observer 67

**If each directed contact has a repeatable delay, 67's later
interval lasts 82 times as long as its earlier one.** Even allowing
a change of two thirds on each delay leaves the later interval
strictly longer. With unrestricted changes the records admit equal
intervals too.

This is a test of clock calibration on level-indexed repair v0.1.
The final law remains open. [Plan](RATE_PLAN.md) ·
[Early intakes](intakes.json.gz) · [Calculation](interval.py) ·
[Late arrival records](live.json.gz)

## 2a · The clock being compared

Use the [complete Level 1 opening](README.md) with seed 2942.
An intake consists of consecutive receipts with no issue between
them. Each worker keeps at least one unit, so any intake gives it
an issue on its next visit. Receipts in separate visits cannot
join into one intake. Date the completion of the intake. The first
three issues following it, or all if fewer, leave at that next visit.
The [earlier contact comparison](../flight_clocks/contact_clocks/CLOCK.md)
explains this dating convention.

At station 67, the first two intakes end at credits 3 and 6.
Both have width three. Two later intakes end at 510 and 513.
Both have width two. They are the departure and return meetings
of the same two streams. Their clocks can be compared without
equating the dates of individual receipts within an intake.

Let $T$ denote a candidate date of completion. Allow each station
an arbitrary repeatable additive response $b_u(w)$ for an intake
of width $w$. Use the corrected date $t=T-b_u(w)$.
For a dated payment $u\to v$ assume a positive delay from its
dispatching intake to its receiving intake in these corrected
dates. First suppose each direction has its own constant delay
$d_{uv}$. There is no reciprocity assumption. The two offsets
cancel within each of the intervals at 67.

## 2b · Calibration from earlier contacts

Use only the first two intakes and their related issues. Number all
tickets on each directed contact including the initial undated ones.
Write $a_u$ for the first corrected date and $r_u$ for the difference
between the first two corrected dates. In the following, $o$ and
$e$ are workers on the odd and even lanes.

1. For **every** working edge the first and second intakes at $o$
   supplied payments into the first and second intakes at $e$.
   The same delay therefore gives
   $d_{oe}=a_e-a_o$ and $r_e=r_o$.
   The working graph is connected, so the common difference is $U$.
2. In the other direction the opening issues from $e$ have no prior
   intake. Use the subsequent payment only where the first intake
   at $e$ paid into the second at $o$. Then
   $d_{eo}=a_o+U-a_e$. One such reciprocal pair proves $U>0$.
3. On a closed path in these calibrated directions the $a$ terms
   cancel. Each even-to-odd payment contributes one $U$. Every
   such path of $2m$ payments therefore takes $mU$.

All four links between the five meetings were measured on **both**
arms. At a meeting either incoming path ends at the same intake
and either outgoing path starts there. The closed sum from 67 back
to 67 is $(69+40+25+30)U/2=82U$. The early interval is $U$.
One constant conversion from receipt count to these dates at 67
cannot satisfy both readings. This conclusion concerns those
dates, without assuming that a stationary worldline or a specific
metric has been established.

Across the nine fresh runs with a reunion, 15 of 16 inter-meeting
segments have both arms calibrated and one has only one calibrated
arm. The exception is the first return segment on Level 1 seed 2930.
Open paths retain the difference of the endpoint dates $a_v-a_u$.
A numerical duration for every open path does not follow.

## 2b · How far can a contact change?

Take each first measured directed delay as its own reference.
Let the second odd-to-even delay and the calibrated late delays
be within a fraction $\epsilon<1$ of their respective references.
Allow each error to change separately. The early gap $r_o$ on a
reciprocal contact is the sum of its two positive reference delays.
Thus

$$
 |r_e-r_o|\le \epsilon d_{oe}\le\epsilon r_o.
$$

Two odd stations sharing an even neighbour on these reciprocal
contacts have gaps in ratio at least
$\rho=(1-\epsilon)/(1+\epsilon)$ in either order. If an odd
station is $2j$ contacts from 67 by a shortest reciprocal path,
its gap is at least $\rho^j r_{67}$. The reference sum on the late
closed route still telescopes, with the appropriate $r_o$ on
each even-to-odd step. The actual late duration is therefore at
least

$$
 (1-\epsilon)\,r_{67}\sum_j n_j\rho^j .
$$

Follow the first recorded exit at every split. The counts $n_j$
of odd destinations at distances $0,2,4,6,8,10$ are
$1,10,23,29,15,4$. For $\epsilon=2/3$ the bound is
$13054/9375$ times the earlier interval. The error allowance is
a sensitivity test. The books have not independently measured it.

## What remains free

One consistent assignment dates successive alternating visits a
unit apart. This proves existence for the contact equations.
No observer needs those indices to compute the ratio.
Without repeatability, apply a strictly increasing change of
dates to that assignment. For example, give the two early steps
a total duration of one and the 164 late steps a total duration
of one. Interpolate with positive slopes elsewhere. The same
payments, intake coincidences and earlier-later relations remain.
One could equally interpolate through the increasing completion
credits at 67. The data alone therefore do not select a physical
proper time. An independent instrument would need to constrain
the changes in delay or distinguish the competing dates.
