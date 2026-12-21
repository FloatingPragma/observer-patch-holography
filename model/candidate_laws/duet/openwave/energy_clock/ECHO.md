# Home 5 times a repayment

**Changing two distant holdings changes the mean duration of an
uninterrupted return by 3.20 ready ticks at home 5.** The reply rates
at the two participating homes stay the same. The probability that
another payment interrupts the return changes. The predicted times
include that selection.

[Four preparations](PREPARE.md) · [Return equations](echo.py) ·
[Forecasts](echo.json) · [Certified intervals](bounds.json) ·
[Fresh continuations](draw.py) · [Sample and native replays](draw.json)

## 2a · How the signal is identified

Take one extra reserve half at 5 from the start, separate from the
two paid halves at A or B. Supply one transfer from 5 to 19. At this
event 5 and 19 each start their own count. They now have respectively
zero and one spare halves. Use the ordinary lottery for everything
that follows. Record two different comparisons.

* **Uninterrupted reply.** The first payment touching **either** must
  be 19→5. The half's identity is then unambiguous. Any other payment
  there is a miss. Transfers elsewhere, waits and quiet turns are
  allowed. Each endpoint can check its own intervening list. The two
  have to compare them. For misses no duration is assigned.
* **First reverse payment.** Count through the first 19→5 payment
  even if other transfers have occurred at either endpoint. This
  always completes with probability one. It need not return the
  original half.

Exclude the starting ticks, include the payment ticks and keep ready
replies when another participant waits. Each clock is local. No
proposal number appears in the observed duration. The first comparison
is sampled below. The second is a prediction from the finite law.

| Location of the two paid halves | A | B |
|---|---:|---:|
| Predicted uninterrupted probability | .267789 | .319731 |
| Observed successes out of 32,768 | 8,775 | 10,431 |
| Predicted ticks at 5, uninterrupted | 24.8312 | 28.0322 |
| Observed at 5 | 24.830 ± .263 | 27.956 ± .265 |
| Predicted ticks at 19, uninterrupted | 23.7107 | 26.5328 |
| Observed at 19 | 23.757 ± .252 | 26.548 ± .250 |
| Predicted ticks at 5, any first reverse payment | 469.477 | 473.060 |
| Predicted ticks at 19, any first reverse payment | 468.071 | 471.074 |

The uncertainties are one estimated standard error across successes.
The experiment uses one sample per **reserve** placement. The simulation
keeps all offers, including nonpayments. It samples every participant's
readiness using its exact upper-sector law. With no active face or load
this suffices to propagate the prices and clocks. Eight trajectories,
two hits and two misses for each placement, also run through the full
native simulator for **both** writer positions. Their payments, clock
counts and the three counts below match. This coupled check supplies
no extra independent samples.

## A local calibration that survives the selection

Consider a question between start and successful repayment. Mark it
with one of three labels when applicable.

1. 5 waits on a question without 19.
2. 19 waits on a question without 5.
3. Both take part in the same load or face question, whatever their answers.

Every marked question leaves the holdings unchanged. Until the first
local payment the ready probabilities are $p_5=d$ and $p_{19}=dz$
where $d=\exp[(\gamma-3)/16]$ and $z=\exp(-1/32)$. In units of one
lottery weight out of 1,200 each participant has 165 opportunities.
They share 80, including four reserve opportunities. Thus the three
weights are

$$
85(1-p_5),\quad 85(1-p_{19}),\quad 76.
$$

These probabilities are constant even as holdings elsewhere move.
The clock law stays in the upper sector. Replacing one labelled
question by another leaves the probability of the remaining payment
history unchanged. Conditional on an uninterrupted reply and the total
number of labels, their counts therefore have the multinomial law
with the three normalized weights. This statement concerns counts.
It requires no ordering of two disjoint waits.

| Paid halves | Waits at 5 | Waits at 19 | Shared questions | Pearson statistic, two degrees of freedom |
|---|---:|---:|---:|---:|
| A | 2,631 | 6,124 | 100,763 | 1.32 |
| B | 3,483 | 8,077 | 134,209 | 1.03 |

Recover each rate from counts as $1-76N_{\rm wait}/(85N_{\rm shared})$.
The estimates at 5 are .97665 and .97680 against .97641. At 19
they are .94566 and .94619 against .94637. The clock calibration
here uses no reservation amounts or history of other payments.
This check reuses the same trials. It explains why a duration by
itself would give a misleading account of the rate change.

## 1 · Calculating return times

Let $h_i$ denote spare halves. A directed payment $i\to j$ is possible
when $h_i>0$ and has probability $2p_i p_j/1200$ per proposal, with
$p_i=dz^{h_i}$. Until an uninterrupted reply or miss there are 171
placements of the other two halves on the remaining 18 homes.
Allowing interruptions gives 1,540 placements of three halves on 20
homes. The payment chain is connected. A finite positive path to
the return exists from every placement, so the means are finite.

For the uninterrupted comparison form $R$ with the total outgoing
payment probability on the diagonal and minus the probability of
each continuing move off it. Let $c$ be the 19→5 rate, $L_i$ the
rate of any payment involving $i$, and $\alpha=165/1200$. If $f$ is
success probability and $v_i$ expected ready count times the success
indicator, first-step conditioning gives

$$
 Rf=c,\qquad Rv_i=(\alpha p_i-L_i)f+c .
$$

Products on the right are pointwise. Any payment touching the endpoint
requires readiness. Only the reverse payment scores on that terminal
step. All other ready marks at that home leave the price placement
unchanged. Divide $v_i$ by $f$ at each launch. Replacing $p_i$ with
one in the reward term alone predicts question counts.

The [integer check](bounds.py) brackets $d z^k$ by adjacent multiples
of $10^{-15}$ using an integer square root and alternating exponential
series. The numerical solutions propose lower and upper bounds.
The checker validates the direction of **each** row inequality
with integers. The inverse preserves order because the pre-stop
matrix has a positive absorption rate in every row and $R^{-1}$
is the sum of its nonnegative powers starting with the identity.
The coefficient $\alpha p_i-L_i$ is nonnegative, so the bounds
on $f$ feed directly into those for $v_i$. The certified widths for
the conditional tick means are at most $2\times10^{-7}$ ticks.

For any reverse payment the solver also includes continuing moves
that give an endpoint a ready mark and change its price. In this
case $f=1$. Weight each ready mark by $z^{-h_i}$ at its incoming
price. The conditional expected weight per proposal is $\alpha d$
at either home throughout. Summing to this common finite-mean stop
forces equal expected corrected counts, 470.963 for A and 473.960
for B. This equality need not hold after selection on an uninterrupted
return.

## 2b · Scope

The launch and reply are shared contacts with two local durations.
A single half is followed without ambiguity only in the uninterrupted
comparison. No light path or physical distance follows. A difference
in return time alone cannot identify a metric delay while ordinary
competing payments predict the same observations.
