# Does time remain after charging the relays for their stays?

**The experiment bounds extra registered ticks.** In 512 complete
circuits of a single spare half, the sender's clock agrees with the
relay clocks after calibration. In a model that assigns the whole stay
at each relay to local service, a one-sided 99% upper limit is **894
additional sender ticks in 10,628 transfers**. There is no bound here
on travel within a stay or on time to which the clock is insensitive.

[Counts](paired.json) · [Reader](paired.py) · [Generator](generate.py) ·
[Local summaries](records.json.gz) · [Finite label calculation](Delay.lean)

## 2a · Define the clocks before subtracting them

Use [the single spare preparation](../HOLDER_RATE.md) at 0, 13, 5 and
19 separately on L0. All homes have single loads, blank edges, reserve 3
and hand $e_3$. Give the starting home another half. Prices remain at
the floor except for the unique holder. All hands stay in the upper
pair of levels. Let offers run freely.

1. The starting home opens an interval on its outgoing payment. Close
   it on the first receipt back there. Both events are reserve transfers.
2. Each intermediate holder reports its local interval from receipt
   to departure. A second visit gives a second interval. There is
   exactly one possible holder at each step along the payment chain.
3. Count load and face questions strictly inside each interval. Count
   the ready replies among them, including when other participants wait.
   Remove any question appearing on both the sender's and the current
   relay's lists from both counts. The shared participants and their
   local event numbers identify it. No comparison needs an order of
   disjoint questions.

Write $X,Y$ for the remaining ready counts of sender and relays.
A relay has the spare. Its ready probability is $q=p e^{-1/32}$
where $p=\exp[(\gamma-3)/16]$ is the sender's probability while
the spare is away. These rates are supplied by the upper-level
[clock rule](../../candidate.py). Question counts provide a separate
test without these two rates.

## 1 · What the protocol forces

Condition on the reserve history, including its stopping decisions.
In this preparation only reserve questions can change the price or
who has the half. The other questions may rotate hands but cannot
change subsequent readiness. Of 1,200 equal lottery slots, 153 load
or face slots touch any one home. If $w$ touch both the sender and
the present relay, then $153-w$ touch each alone. The value of $w$
can vary on the route. The two exclusive weights stay equal.

For each intervening draw keep whether it supplies an exclusive
question. The label is a fair coin, independent between retained
draws. If instead one keeps whether it supplies an exclusive **ready**
reply, the label has sender probability $\pi=p/(p+q)$. The common
weight cancels even on a fixed route. Summing over all such histories
leaves $X$ binomial with count $X+Y$ and probability $\pi$ given
that total. No one has to read a proposal index or the order of the
two tapes. Selection on the separate nonreserve clock counts would
invalidate this argument.

## The older discrepancy and a replication

The retrospective reader traverses the two [existing
archives](../HOLDER_RATE.md) by local event number, checking the
original content hashes. It uses only complete returns to each
starting home. The older runs had already attracted attention for
unusual timing. These retrospective tails are descriptive.

| Stop | Returns | Transfers in them | Sender only | Relay only |
|---|---:|---:|---:|---:|
| 96 transfers per launch | 22 | 291 | 6,110 | 6,337 |
| 400 ready reserve questions at the holder | 38 | 677 | 14,886 | 15,364 |
| Fresh, 128 returns per launch | 512 | 10,628 | 242,613 | 243,231 |

The old pooled question fraction .491744 gives a two-sided fair
binomial tail of .000657. The new stop and two 99% comparisons were
chosen before generating the four new histories. All complete
circuits enter, including short ones. The halves move without reset.
There were 34,978 shared questions.

| New comparison | Observed sender count | 99% central reference interval |
|---|---:|---:|
| Exclusive questions, fair labels | 242,613 | 242,024–243,820 |
| Same questions, old fraction held fixed | 242,613 | 238,013–239,809 |
| Exclusive ready replies, calibrated labels | 236,763 | 236,237–237,997 |

The earlier deficit did not repeat. The middle comparison treats
the old estimate as a point prediction. The [results](paired.json)
also separate the 161 immediate returns and 351 longer ones.

## 2b · What would an extra delay change?

As an explicit competing observation model, let $f$ additional
registered ticks occur at the sender alone. Conditional on $f$ and
the number $n$ of ordinary marks, suppose the latter still carry
independent labels with probability $\pi$. No fixed distribution
of $n$ is required. Then, for $0<u<1$,

$$
 E[X-(p/q)Y\mid n,f]=f,\qquad
 E[u^X(1+(1-u)p/q)^Y\mid n,f]=u^f.
$$

Each ordinary mark has expected factor one. For any mixture the
mean product equals one only if extra ticks are absent almost surely.
[Lean](Delay.lean) proves the conditional recursions, second moment and
finite-mixture claim. For arbitrary counts the mean follows by summing
nonnegative conditional expectations. At $u=.99$ the mean of the
512 scores is 1.01045, with conditional standard deviation .01460
under the ordinary model. The dispersion uses the observed pooled
totals of each circuit. A sample mean above one is possible.

For the pooled totals $X=236763$, $Y=230176$, consider a proposed
$f$ between 0 and $X$. The conditional lower tail of
$\operatorname{Bin}(X+Y-f,\pi)$ at $X-f$ decreases with $f$ because
the same relay count must arise in fewer trials. Inverting this
one-sided test after the replication gives .010024 at 894 and
.009985 at 895. At the true $f$ this tail falls below .01 with
probability at most .01. The resulting upper limit is .08412 per
transfer for this record. It concerns the realized count. It makes
no claim of a universal mean delay.

**Sensitivity to the service definition.** End each relay's counted
service one exclusive ready mark early when available. This removes
9,656 marks. The calibrated difference per transfer changes from
−.0677 to +.8697 and the mean product falls to .8550. This deliberately
altered reading depends on the relay labels, so the former interval
does not apply. A physical flight time would require independent
identification of both the signal and the end of service.

## Reproduction

Seeds 202612220420 through 202612220423 correspond to the homes in
the order above. The generator samples the full offer distribution,
including every readiness question, exploiting the invariant upper
sector. It replays the entire first circuit of each stream with the
native comparison and checks the local joins. Each stored report
contains the intermediate recipients, the sender's load, face and
ready counts, and each relay's three counts followed by the shared
load and face counts and the two shared ready totals. The compressed
record preserves sufficient counts for these tests. The [return
distribution](RESPONSE.md) uses the same sender marks **before**
removing shared questions.
