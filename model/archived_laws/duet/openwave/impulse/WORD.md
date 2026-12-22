# Return probabilities after full repayment

Duet L0 · 1 and 2a · 22 December 2026

**The more expensive trip can be more likely to succeed even when
its entire cost is refunded.** For an outward step on a written
edge and a return, reversing the writer changes the complete success
probability by a factor of 1.2840. Taking a second step before turning
raises the factor to 1.6487. The prices during the trip predict both
ratios. The next approved opportunity after restoration has no residual
price bias in this comparison.

[Calculation](word.py) · [Branch probabilities](word.json) ·
[Fresh reversal rates](../REVERSE_RATE.md). Run from the repository root

~~~sh
python -B -m model.candidate_laws.duet.openwave.impulse.word
~~~

## A distinct return experiment

Set every reserve to **6 whole units**, twice the floor, with blank
edges. Use opposite signs $s,-s$ at 0 and 1, a third sign $t$ at 6
and singles elsewhere. Start 0 and 1 on the upper ray 4. The other
hands use the ordinary opening. Also check all hands on ray 4.
Both $s$ and $t$ can be positive or negative.

Ask the strict comparison 0–1 at setting 0. Then move $t$ from 6
to 0. This leaves a single travelling sign. In the like arm $s=t$.
In the opposite arm $s=-t$. The incoming prices before the trip
agree across arms. The 0–1 writing has opposite sign.

Now take an outward path from 0 listed below and retrace it exactly.
Every move uses its moving setting. A hit requires **both ready at
every question**, including the strict comparison and the launch.
Every wait is a miss. Sum over the complete work and phase outputs.
Each participant reads its own questions and ticks. Successive
contacts have a common home. In particular 0 can match the departure
and return without assigning durations to the distant contacts.
Depth counts outbound edges. It is not a physical length.

| Outward path | Like hit | Opposite hit | Ratio |
|---|---:|---:|---:|
| 0→1 | .181555 | .141395 | 1.284025 |
| 0→1→2 | .085417 | .051808 | 1.648721 |
| 0→1→5 | .085008 | .051560 | 1.648721 |
| 0→4 | .150335 | .150335 | 1 |
| 0→4→3 | .062325 | .062325 | 1 |

The table uses $t=+1$, ordinary hands outside 0 and 1 and prescribed
settings. These are finite instrument probabilities. No sampled
frequencies enter. The code also computes the corresponding free
matches. Require just the listed questions at each participant
through its final listed contact. When the set of homes with a
pending question is S, the required moving setting has probability
$(13/1200)/P(\text{touch S})$ at the next offer involving S.
The fixed strict setting has the same weight. All unrelated offers
are summed out. The overlapping list orders the questions. The same
lottery factor multiplies both arms. The first free match in the
table has probabilities $7.39\,10^{-7}$ and $5.76\,10^{-7}$.
Via 2 the probabilities are $2.49\,10^{-10}$ and $1.51\,10^{-10}$.
The prepared comparison and the free frequencies need different
sample sizes. Neither uses the samples of [the hold test](BIAS.md).

## The payment changes later admissions

A positive or negative gain $f$ of one at the lower address costs
$1+2ef$ whole units on the incoming edge $e$. The first crossing
0→1 charges three units in the like arm and refunds one unit in
the opposite arm. The two participants share the change equally.
A further fresh step costs one in either arm. Retracing refunds
each earlier debit or charges back its refund. Both directions are
funded throughout. At the end each arm recovers every load, reserve
and edge reading it had immediately before departure.

The question making the first crossing has equal success probability
in both arms. Its payment affects later questions. At depth one,
the summed incoming prices on the return are 9 in the like arm and
13 in the opposite. At depth two, compare the price sums at every
question after the first crossing.

| Remaining questions | Like sums | Opposite sums | Differences |
|---|---|---|---|
| 1→0 | 9 | 13 | 4 |
| 1→2, 2→1, 1→0 | 10, 9, 9 | 12, 11, 13 | 2, 2, 4 |

At the intermediate questions only the traveller has the changed
price. The last question also involves the single left at 0.
The additional depth therefore doubles the cumulative difference.
The same reasoning applies via 5. The paths via 4 avoid the writing.

## Why the other detector effects cancel

For a ready reply at price $Q$ the native amplitude factors as

$$
M_R(Q)=\exp[(-1/2+i)\beta Q]\,
       \operatorname{diag}_g\exp[(1/2-i)\beta g].
$$

At fixed settings and successful branches the two arms have the
same ordered turns and exchanges. The strict sign and every central
link are scalar on each ordered list of local triplet and doublet
sectors. Summing the native sharp detector outcomes preserves that
sector structure on effects, by [the coarse detector
proof](../BACKREACTION.md). Therefore the central link differences
do not enter the hit probability. Every remaining dependence on the
prices factors out as the product of $\exp(-\beta Q)$ over ready
participants. The argument also explains why retaining a particular
fine phase label or including a wait without recalculating its filter
can invalidate the cancellation.

Write $P_+$ for like and $P_-$ for opposite. The common settings and
price-independent detector factors cancel. For the written routes
of depth $d$ the previous sums give

$$
\log(P_+/P_-)=4\beta d .
$$

Dividing by $\beta d$ reads the four-unit work contrast. The
[price calibration](../free_age/PRICE_CALIBRATION.md) gives a
separate check on the native value $\beta=1/16$. The code uses
the complete ready Kraus branches, checks factorization after
summing each receiving instrument and compares every conditional
rate with the incoming price difference. A final prescribed 0→6
offer after the trip refunds the injection. Its both-ready probability
agrees across writer orientations for every tested route. This last
comparison uses the prescribed schedule with no other intervening
question at 6.

This explains an observable work bias during motion even when no
net work remains. Changing the route can alter the raw rates through
the hands. These tests isolate the part due to the signed bill.
They do not establish an independent recoil, a limit speed or a
wavelength. The clocks count local readiness only.
