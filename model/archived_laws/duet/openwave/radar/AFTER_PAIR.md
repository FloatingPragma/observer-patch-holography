# What remains when both detector answers are hidden?

**The two endpoint clocks retain the pairing after cancellation.**
On the balanced [controlled comparison](JOINT_SIGN.md) their
classifications disagree with probability **.425620** under
opposite responses and **.310610** under common responses,
each within .0008. A separate pair of observers, 4 and 5, can
recover the contrast from their joint receipts of neutral work.
No charged load arrives at either listener.

[Calculation](after_pair.py) · [Earlier fixed-price test](../SECTORS.md)
· [Free motion comparison](CONJUGATES.md)

## 1 · Keep the same preparation

Use both balanced openings of the [two-route experiment](JOINT_SIGN.md)
through the final shared comparison at 0 and 1. Leave the two sharp
measurements in place and hide their results from all the readers
below. This is a calculated follow-up with a controlled start.
The [192 free releases](fresh.json.gz) use a different opening.

At the meeting both incoming hands are upper. The terminal tag at
each home is either 4, leaving $e_4$, or 0 or 3, leaving equal
weights on $e_0$ and $e_3$. The choice of relative phase within
the latter pair is invisible to the subsequent readers.
All loads are now single. The three squared seams cost three
units, the faces are stable, and the reserves sum to 169.
Subsequent ordinary comparisons keep all hands at their homes.
Ready filters and quiet turns preserve the doublet D and triplet T.
Thus all future record probabilities are exactly reproduced by
averaging over these sectors with their indicated weights. This
follows by applying the block-preserving operations to each complete
history and tracing at the end. It applies to joint records even
when the later reserve transfers couple the two clocks.

The resulting channel from the hidden tag bit to D has probabilities
$1/2,1$ on inputs 0 and 1. The channels at the two endpoints act
independently **conditional on the two tags**. Future answers need
not be independent. A reader can test the prediction without any
sector measurement as follows.

## 2a · A stopping rule for changing prices

After the shared meeting each of 0 and 1 independently counts its
next $H=6144$ ready replies. Include a ready reply when a partner
waits. At every question, even a refusal, add $\exp(-Q/16)$ to
$A$ using that home's incoming reserve. Include the last question.
Call the record D if $A\le aH$ and T otherwise, with

$$
 d=e^{\gamma/16},\qquad t=e^{1/16},\qquad
 a=\frac{\log(d/t)}{d-t}=.8927134465\ldots.
$$

Use the formula for the threshold. There is no alignment of
6144 ticks across homes. Each home compares its answer with the
other after both finish. A home has a fixed positive probability
of being addressed on each ordinary proposal. Its price lies in
$[3,112]$ since the other nineteen reserves stay at least three.
Thus readiness has probability at least $e^{-112/16}$ at each
of its questions and the test finishes almost surely.

**Finite error bound.** Let $X$ count the ready replies so far.
On D, the next conditional probability is $d\,\Delta A$.
On T, even after arbitrary quiet turns it is at most $t\,\Delta A$.
For $r=d$ on D and $r=t$ on T, the process

$$
 \exp\big(\lambda X-r(e^\lambda-1)A\big)
$$

starts at one and has conditional mean at most its previous value.
Use $1+x\le e^x$ on the Bernoulli increment. This works for either
sign of $\lambda$ on D and for $\lambda\ge0$ on T. Set
$\lambda=-\log(ra)$ in each case. Since $ta<1<da$, at an erroneous
call the exponent is at least $H(ra-1-\log(ra))$. Stop first at a
bounded count of questions, then take the limit by nonnegativity.
The chance of either type of error is bounded by

$$
 e^{-H(ra-1-\log(ra))}<.000389.
$$

Both exponents are equal by the choice of $a$. The checker uses
160-bit interval arithmetic for these inequalities. The chance
that either endpoint misclassifies is below .000778 by addition,
even with shared questions. This proves the stated finite reading
without simulating a long sequence of ticks.

## 2b · Two listeners and the first neutral payments

In a separate reading after the same controlled start let the
normal lottery continue. At 4 and 5 observe whether one half of
reserve arrives from 0 and 1 respectively. Choose only by offered
addresses and directions. The **first** proposal touching either
member of each pair must be its directed reserve question from
the endpoint to the listener. Both sides retain waits. Determine
eligibility from the matched first reports after release. No
arrival or readiness criterion is used in matching.

Each pair has 250 of the 1200 equal lottery slots touching at
least one member. Of these, 80 touch both pairs. A prescribed
direction has two slots. The first of the two required questions
must win among 420 slots, in either order. The other must then
win among 250. The probability is $2(2/420)(2/250)=1/13125$.
One may instead supply both questions directly as a controlled
instrument. The numbers below are conditional on those addresses.
For an unselected joint receipt statistic scored zero elsewhere,
multiply its mean by $1/13125$.

The four homes involved have price 8.5. Both listeners remained
upper through the earlier holds. Put $p=e^{(\gamma-8.5)/16}$
and $g=e^{-8.5/16}$. Given the hidden bit, the probability the
endpoint answers ready on its first question is $(p+g)/2$ or
$p$. The listener independently answers ready with probability
$p$. The paid bit therefore has conditional means
$q_0=p(p+g)/2=.443208$ and $q_1=p^2=.479388$.
Only existing reserve moves, exactly half a unit per payment.
The native checker sums the strict work and phase answers and
replays all four readiness branches on each contact.

| Reading | One home's yes probability, both models | Opposite disagreement | Balanced common disagreement |
|---|---:|---:|---:|
| Endpoint first ready | .667008 | .444850 | .443594 |
| Listener paid | .461822 | .497388 | .496786 |
| Late D call, ideal sector values | .757243 | .425620 | .310610 |

The finite D-call error above also bounds the departure of either
marginal from the ideal value. None of the three comparisons
requires a terminal phase answer as input.

### Why a raw difference is insufficient

An unequal mixture of common responses can reproduce the raw
receipt disagreement. Its two extreme rates are .494822 and
.498750. Instead for each paid bit $Y$ form $Z=(Y-q_0)/(q_1-q_0)$
and compare

$$
 Z_4+Z_5-2 Z_4 Z_5 .
$$

Given the terminal bits, each $Z$ has mean equal to its bit and
the two results factor on the disjoint offers. The expected score
thus recovers the hidden disagreement **.731454** under either
opposite assignment and **at most .280047** under any mixture
of the two common assignments independent of the final setting.
This inversion amplifies sampling errors because $q_1-q_0$ is
only .03618. No sampled receipt precision is claimed.

For the late clocks the same argument uses $Z=2Y-1$ on a D call.
The joint score lies in $[-4,2]$. The classification errors shift
its mean by less than $6(.000778)<.0047$ in either model. The full
late comparison thus also distinguishes a biased common mixture.

These are local memory and neutral payment predictions on a
specified preparation. The control preserves the marginal payment
rates and mean outlay. The result does not show an emitted wave,
a measured radiation spectrum or conversion of a pair's rest energy
into two freely propagating signals.

## 2a and 2b · Transfer to the 192 unsteered paths

The stopping rule also applies to the arrival addresses of the
[free pair panel](CONJUGATES.md). Start the two clocks immediately
after their strict comparison. All loads are then single even if
faces still have work to release. The total opening budget is
172 and each reserve is at most 115. All other premises of the
clock bound hold. Use the incoming prices in each new history.
The balanced table above and the two listener addresses are
specific to the controlled schedule.

For each free path keep only the motion prefix and the contact of
the strict meeting. Average over the fair strict setting and both
unseen tags. The [reader](late_free.py) prints one score per possible
pair of late calls in order TT, TD, DT, DD, with the journey from
0 first. It uses the four predicted rows of probabilities for the
ideal sectors. Call them $p,q$ for the opposite assignments and
$u,v$ for the common ones.

Project $p-u$ perpendicular to both $p-q$ and $u-v$. Use zero if
the result has negligible range. Otherwise scale to range one and
shift all four scores by a constant until the lower of the two
opposite expectations and the higher of the two common expectations
straddle zero symmetrically. Use zero if their order fails.
The reader checks all four resulting expectations directly.

Of 192 prefixes, 181 yield a nonzero score. On 142 the separation
survives the classification and numerical allowances individually.
Keeping **all 192** and giving each equal weight, the mean predicted
score is at least **+.00303** under opposite responses and at most
**−.00303** under common responses. The bound allows arbitrary
weights within either pair of assignments at each prefix. It uses
the ideal mean margin .0038346, subtracts .0008 for two possible
classification errors and allows $10^{-8}$ per joint tag cell as in
the [direct numerical check](conjugate_check.py).

This is a conditional prediction for repeats given those motion
prefixes. No conditioning on the realized tags, settlement suffix
or future prices enters it. The archive ends at settlement. It
contains no 6144-tick comparison. A sample of 192 does not guarantee
enough precision to resolve a mean of this size.

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.after_pair
python -B -m model.candidate_laws.duet.openwave.radar.late_free
~~~
