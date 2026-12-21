# The same sign at two clock rates

Duet L0 · 22 December 2026 · 1 and 2a · OW-02, OW-03 and OW-30

**A signed load visits 6 and returns to 0. Its probability of
ticking changes. The phase step per tick stays at .0625 radians.**
The two measurements answer different questions. A wait changes
the odds of the next answer and gives zero phase step on this test.
A tick advances the phase even when a partner refuses.

[Phase comparison](FILTERS.md) · [Free continuations](SAMPLE.md) ·
[Two clocks on the same returns](BRACKET.md) ·
[Forecast before hearing back](SILENCE.md) ·
[The other traveller](ECHO.md) · [First visit](../collective_modes/README.md).

At 0, after refund, a random choice lets us compare the next tick
after paying, receiving or moving. **Paying makes the next tick more
likely.** The independent draw gives 83.30% after paying against
79.04% after receiving. This is a local payment effect. At equal
price the exact calculation predicts a smaller difference between
moving and staying. The sample does not resolve that difference.

[Calculation](visit.py) · [All ages and controls](visit.json) ·
[Independent draws](confirm.py) · [Counts and intervals](confirm.json) ·
[Tag selection audit](audit.py). From the repository root run

~~~sh
python -B -m model.candidate_laws.duet.openwave.second_visit.visit
python -B -m model.candidate_laws.duet.openwave.second_visit.confirm
python -B -m model.candidate_laws.duet.openwave.second_visit.audit
python -B -m model.candidate_laws.duet.openwave.second_visit.settle
~~~

## 1 · The same sign moves twice

Give home 0 a double or vacancy, and 1, 4, 15 and 16 the opposite
type. Other homes are single. Prices are 3.5 at 0 and 6 and 3
elsewhere. Start with blank edges, a sharp ground hand at 0 and
the upper hand $e_4$ elsewhere. The first joint approval touching
0 or 6 must move the sign from 0 to 6 with tag 4 at the new single
at 0. All earlier refusals enter. Its probability is .04691792
as in the [earlier visit](../collective_modes/README.md). Here
two more opposite signs are present. At the floor neither can
take a single's place. Their upper admission rates are unchanged.

1. After arrival at 6 count its own ready marks $n$ until the sign
   cancels with 15 or 16 or returns to 0. Include the last mark,
   every hold and every ready answer with a waiting partner. The
   return refunds the one unit paid by the two homes at launch.
2. After refund start a second count $m$ at 0. Ask whether the
   first change of load, edge or price on either journal is the
   **same** 0–6 event on both. Record the age for a shared change.
   Put other changes in one miss category. Neither observer has
   to rank two disjoint events.
3. A shared change is a move back to 6, a half-unit paid by 0 to
   6 or a half-unit paid by 6 to 0. Read the sign holder's ready
   bit on its **very next question**, with no restriction on type,
   setting or other answers. Read at 6 on a move and 0 otherwise.

These questions follow the unique sign of the starting type.
The reports on the single exchanged in the other direction are
[separate evidence](ECHO.md). A second move is not needed to
score a reserve transfer. Every qualifying launch enters the joint
frequencies. The report of a rate given a particular ending uses
all occurrences of that ending.

### Settlement and delivery

The [integer check](settle.py) exhausts the states reachable before
the first cancellation. There are 210 ways of placing two extra
reserve halves on a blank sphere and 11 one-edge excursions per
sign. Each excursion consumes both halves. An unapproved action
leaves those records unchanged. No face can release work with at
most one unit edge present. The code checks all load and reserve
settings on each placement. Every placement permits a strict
repair. Its result has at most two unit edges, stable faces and
only one remaining sign type. All 20 homes agree on that type.

The proposal of an available strict repair and both approvals has
a uniform positive lower bound because all prices are bounded.
The chance of avoiding every cancellation forever is zero. The
comparison can therefore be completed on settled histories.
Previous-version union of neighbour records reaches every home
in five rounds. Neither a round nor a proposal index sets a clock.

## 2a · Predicting the next answer from the first visit

The first calibration uses the **probabilities** at 6 and 15 under
this opening. These are computed by the native instrument. No
sampled accuracy is attributed to the inversion. In particular,
the following forecast does not fit the next-answer data at 0.

* Measure $f_j$, the chance that 6's first $j$ questions after
  launch all give waits, for $j=0,1,2,3$. While 6 waits the
  traveller cannot turn and retains price 3. Thus
  $f_j=a(1-p_0)^j+(1-a)(1-p_1)^j$. Solve the two linear equations
  $f_{j+2}=b f_{j+1}+c f_j$ and take the two roots of
  $x^2-bx-c$. Subtract them from one. The lower rates are
  .8290291 and .8824969.
* The probability of leaving 6 per ready mark is $h=.38464630$.
  Five settings can end the visit. Each has proposal weight 13
  out of 165 touching 6 and needs one upper peer to approve.
  Infer upper readiness $d=165h/65=.9764098$.
* Fit the [three-coordinate recurrence](../collective_modes/README.md)
  on the early cancellation probabilities at 15 for both signs.
  With the calibrated turn it yields the signed elementary angle
  $\omega=.0625$. Independently $\beta=\log(p_1/p_0)=.0625$ for
  the unit score gap. The price slope and angle are equal in the
  law. They are separately recovered here. As a second test,
  [four input histories](FILTERS.md) recover the phase and rates
  on both visits without using the turn axes in the inverse.

The same exponential admission law and the half refund predict
all ready probabilities at 3.5 by multiplying the first three
rates by $e^{-\beta/2}$. The price 4 rates take another such step.
These conversions use the specified work and score units.

### Keeping every earlier history

On the two active triplet directions the ready amplitudes, up to
common phase, are $\sqrt{p_0}$ and $\sqrt{p_1}e^{-i\omega}$.
Write $R,W$ for the unnormalized maps on the four population and
coherence coordinates after a ready or wait. A mark after any
number of waits is $D=R(I-W)^{-1}$. Let $U$ denote the action
of the moving turn on those coordinates. On the first visit a
particular active setting has conditional probability $\eta=h/5$.

Before the first exit, keep the number $k$ of approved holds
modulo 12. The initial marked column is $DU$ acting on ground,
at $k=0$. To advance one mark on survival, apply $D$ with weight
$1-6\eta$, or the inverse turn then $D$ with weight $\eta$ and
increment $k$. On refund apply $U$ with weight $\eta$. The
returning single gives tag 4 at 6 with probability

$$
1-\frac{1+1/\sqrt5}{2}\sin^2\left(\frac{(k-1)\pi}{12}\right).
$$

This follows by composing its $k$ turns with the reversed turn
on refund. Both exterior contacts at 0 are unfunded until then.
The other tags 0 and 3 split the complement. Treating tag 4 as
independent of the hold history would change the comparison.

At the second visit let $B$ sum surviving contacts without a ready
at 0 and $C$ sum those with a ready at 0. Both include the peer
at 6. The [weight calculation](ECHO.md) gives the maps for all
settings touching either participant, including losses while 0
sees no question. If $J$ reads a shared ending, the weighted
answer at second age $m$ is

$$
J(I-B)^{-1}\big[C(I-B)^{-1}\big]^{m-1}X
$$

on the returned column $X$. The sum over $m$ is $J(I-B-C)^{-1}X$.
On refund tags 0 and 3 the single at 6 has half upper and half
ground weight. For outputs on the **sign alone** the two blocks
can be summed separately. Both can turn on a hold. Replacing them
by a fixed mean admission probability would miss that dependence.

### What a shared payment predicts

The three endings have proposal weights 13, 2 and 2 out of 1,200.
All are affordable, ask the same two homes and use the same two
approval filters. Given a shared ending the proportions are therefore
$13/17,2/17,2/17$ for every pair of ages and every refund tag.
On a reserve transfer the hand does not turn. Write $P_D,P_C$
for next readiness after debit and credit. The price difference
is one unit, so

$$
P_D/P_C=e^\beta=1.06449446\ldots .
$$

This holds before and after pooling ages within either sign. A
move leaves the same price as the debit and applies a turn before
the next reading. The first-visit calculation gives the following
predictions, conditional on launch for the shared column and on
the indicated cause for the other columns.

| Initial sign | Shared ending | Move | Debit | Credit |
| --- | ---: | ---: | ---: | ---: |
| Double | .0426190 | .849618 | .838971 | .788140 |
| Vacancy | .0426194 | .850358 | .839091 | .788253 |

In the [receipt](visit.json) a key `n/m` uses 0 for the sum over
all ages on that side. Rows pool the refund tags, then isolate
4 and the group 0 or 3. The first column keeps the mass per launch
including the tag filter. The next three columns are conditional
rates in table order. The controls erase coherence upon refund,
stop the second phase or change its advance by factors $7/6$ or
$e^{\beta/2}$. Erasure lowers pooled readiness on a move by .00776
and .00836. A reserve-proportional step changes the same readings
by less than .00009. The filter comparison is needed to resolve
the latter change.

## What the fresh sample establishes

The [first sample](SAMPLE.md) suggested a comparison of debit
and credit and a separate test of tag memory. We fixed four new
seeds, 202612220200 through 202612220203, before the second draw.
Each gives 65,536 independent continuations per sign conditional
on the qualifying launch. No extra seeds were added.

| Sign | Move | Debit | Credit |
| --- | ---: | ---: | ---: |
| Double | 7,286 / 8,552 | 1,082 / 1,300 | 959 / 1,228 |
| Vacancy | 7,083 / 8,368 | 1,128 / 1,353 | 1,074 / 1,344 |

All six forecasts fall in the [simultaneous 99% intervals](confirm.json)
using exact binomial limits with a Bonferroni correction. The pooled
debit-to-credit ratio is 1.054. For the first directional test,
condition on the two payment counts and total ready answers within
each sign. Under equal rates the number ready on debits is
hypergeometric. Convolving the two distributions gives one-sided
$p=4.50\times10^{-5}$ for excess readiness after debit.

For the second test, the [single's two informative tags](ECHO.md)
match in 473 of 599 cases. Removing its relative phase predicts
agreement with probability one half on the same selection. The
one-sided binomial tail is $1.74\times10^{-48}$. Both tests pass
the prespecified .005 threshold. This rejects that specific loss
of memory. A classical tag channel is a further alternative.

**There is a shortfall in the number of informative pairs.**
The initial and fresh draws give 129 and 599, against predictions
of 163.10 and 652.39. The combined 728 against 815.49 gives a
descriptive lower tail of .000971 in the two-sign binomial model.
This count audit was added after inspection. It is separate from
the two planned conditional tests. The [stage audit](audit.py)
finds fewer refunds than expected and a further shortfall on
the final tag selection. The [unreduced calculation](FULL.md)
agrees with the reduced probability. The origin of the shortfall
is unresolved. We retain all counts and make no claim that every
frequency agrees.

## 2b · What is still missing

The same charge travels between the two marks. Earlier payments
and the two clocks can be compared by their shared events.
One carried internal oscillator and local admission prices account
for these predictions. No calibrated distance or independent
inertial mass entered. These results leave the relation of either
clock to proper time, an absolute action unit, a spatial wavelength
and a gravitational response to a separately measured source open.
