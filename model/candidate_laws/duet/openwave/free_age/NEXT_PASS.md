# After a full refund, which neighbour takes the next sign?

22 December 2026 · Duet L0 · 2a · OW-03, OW-04 and OW-20

**The neighbour just visited is less likely to accept the next
transfer.** Its own last detector reading predicts the change even
when every edge and reserve is back at its opening value. On a
separate reading of the 6,144 free releases, the same response law
predicts 3,780 first answers after refunds better than the best
eight constant rates split by price, sign and destination.

[Calculation](next_pass.py) · [Numbers](next_pass.json)
· [Launch](README.md) · [Earlier directional comparison](../RECOIL.md)

## Same bill, two different routes

Use the [ground launch](METHOD.md). Compare the records in which the
first two offers touching the three homes 0, 4 and 6 are approved load
moves taking the double from 0 to 4 and back, or to 6 and back.
Require the next offer touching the three to propose a move from 0
to the indicated destination. This matching uses the question lists
of the three participants. Other offers outside the three do not
change their hands, prices or the two specified edges. The opening
has only three spare halves and all are at the three homes.

Both trips cost one unit followed by a one-unit refund. Both give
the sign two ready ticks. Sum each work and phase answer on the trip
with its probability, retaining the effect on approval of the return.
Score the destination's ready bit and whether the third offer
actually moves the double, including refusals.

| Next reading | Via 4 | Via 6 |
|---|---:|---:|
| Ready at 0 | .816250 | .816250 |
| Ready at 4 | .943847 | .946369 |
| Ready at 6 | .946369 | .939908 |
| Move to 4 if offered | .770415 | .772473 |
| Move to 6 if offered | .772473 | .767200 |

Each column describes two possible third offers on different trials.
The first two approvals have conditional probabilities .617235
and .615838 respectively given the two proposal settings.
An unvisited neighbour has no intervening question. Reversing the
initial signs and settings, or starting the traveller on upper ray
4 instead, reproduces the neighbour probabilities. Changing to the
upper traveller raises 0's own probability to .946369. The absolute
move probabilities change accordingly.

## Why the effect survives the refund

On the return, the home that gives up the sign measures the newly
received single. At incoming reserve $Q$ define
$p_g=\exp[-(Q-g)/16]$, with $\gamma=(3+\sqrt5)/2$.
The [phase analyser](../../candidate.py) and diagonal ready test
give these next-question probabilities.

| Last tag of the single | Next ready probability | At 3.5 |
|---|---|---:|
| 0 or 3 | $(p_0+p_\gamma)/2$ | .874946 |
| 1 or 2 | $p_1$ | .855345 |
| 4 | $p_\gamma$ | .946369 |

The unvisited hand remains in the upper doublet. A visited tag 4
gives the same reading as that control. On the short paths, the
probabilities of leaving a different tag are .035167 via 4 and
.090092 via 6. The resulting deficit has a definite sign because
every other tag has lower readiness. At the third offer the direction
is fixed and affordable. The two local approvals therefore give the
move probability by multiplication conditional on the earlier records.

The native odd transfers consist of local filters, turns, exchange
and a measurement on the new single. For a product opening the
traveller on these two approved moves remains a separate factor
at each step. The probability of the record factors into a term
for the traveller and a term for the opposite hand, including the
second approval and the tags on the singles. With the moves fixed,
normalizing cancels the traveller term in the distribution of the
last tag. The calculation also checks the product of the two mean
ready probabilities against the full branch sum. The local tag is
sufficient for the neighbour's **next** answer. A signed force, an
extra store of work after refund and continued persistence of that
tag through further turns do not follow.

## Check the forecast on the recorded answers

The two checks reuse the [archived releases](METHOD.md). No extra
comparison is inserted in them. They test the conditional receiver
forecast, separately from the route contrast above.

* **Guided.** In each of 2,048 trials take the first actual question
  after each of the first two refunds. Both are at 0–4. Receiver 4
  answers before the outcome is known. Keep waits even if the move
  is retried. The 4,096 answers include 3,870 ready. Summed forecasts
  are 3,860.24 using tags and 3,876.33 assuming an unvisited hand.
  The second is closer on the total. The distinction lies in *which*
  questions get a ready answer. The 223 tags other than 4 precede
  33 waits, against about 12 expected at the unvisited rate.
* **Free.** The sign starting at 0 returned 3,893 times. Read the
  first question of the home it left, 4 or 6, whatever the setting.
  The archive includes 3,780 such questions, 313 in the follow-up
  after cancellation. The other 113 lie beyond the recorded window
  and contribute no score. Price is measured on each refund and
  confirmed before the question, either 3.5 or 4. Use the most
  recent tag before the question. No intervening question at that
  home is allowed.

| Log likelihood gained by using the tag, nats | Guided | Free |
|---|---:|---:|
| Over an unvisited neighbour at the same price | 13.016 | 18.282 |
| Over best constant rates within groups | 7.827 | 7.464 |

In the guided comparison the four groups use launch sign and trip
number. This is a follow-up diagnostic. In the free comparison the
eight groups use sign, home and price. For a group with $y$ ready
and $n$ waits use $y/(y+n)$ for its best constant rate. The receipt
lists the counts and tag log likelihood in each group. These are
scores of sequential conditional probabilities. Whether a question
is scored is known before its answer. For a fixed competing
conditional probability at each such question, the product of the
successive likelihood ratios has expectation at most one under that
competitor. The best fitted denominator is at least as large as any
fixed denominator in its family. Both comparisons clear the
$\log 100$ diagnostic threshold separately. These checks share data
with earlier tests and carry no joint significance claim.

Run from the repository root with assertions enabled.

~~~sh
python -m model.candidate_laws.duet.openwave.free_age.next_pass
~~~
