# Equal clocks on arrival, different access to the next neighbour

22 December 2026 · 1 and 2a · Duet L0 · OW-02, OW-04 and OW-20

**At identical arrival prices and the same next ready probabilities,
the sign can enter 5 on one preparation and cannot on the other.**
Observer 5 recorded 709 arrivals in 1,024 two-question trials on
the first and none on the second. One more reserve half at 5 removes
the exclusion. There is a detectable change of motion downstream of
the source. The cost of using the next link explains it.

[Native probabilities](further.json) · [Trial summary](relay.json)
· [Answers](relay.json.gz) · [Exact branches](further.py) · [Sampler](relay.py)

## Change the price before the crossing

As in the [free flight](README.md), put signed loads $s,-s,t$ at
0, 1 and 6 respectively. Use blank links and upper ray 4 throughout.
Prepare three approved comparisons. Cancel on 0–1 at setting 0, move
the surviving $t$ from 6 to 0 and then take it from 0 to 1.
Require work 3 and tag 4 at each newly received single.
Change the initial reserves as follows. All omitted prices are 3.

| Source relative to traveller | At 0 | At 6 | At 13 | Approval and tag probability given settings |
|---|---:|---:|---:|---:|
| $s=t$ | 5 | 6 | 3 | .100479 |
| $s=-t$ | 3 | 4 | 7 | .165662 |

These openings have the same total energy. Observer 13 holds the
compensating four units away from the detecting face. The history
of the travelling sign is fixed by the single remaining load and
the matched moves. Its arrivals at 0 and 1 are recorded at different
homes. No common clock zero is used.

After injection at 0 the reserves of 0 and 1 are 5.5 in the first
case and 3.5 in the second. The onward bill to 1 is +3 or −1.
After payment both homes have **4** in either case. Both have
two approved load contacts on the 0–1 edge. On the full three-question
preparation 0 counts three ready answers and 1 counts two.
Homes 5, 6 and 15 are at the floor. Repeat with 5 at 3.5 throughout
preparation.

## Two further questions

1. Offer face 5 to homes 0, 1, 5, 6 and 15 with payee 15. On this
   question 1 is ready with probability .917252 and 5 with .976410
   at the floor, regardless of the writing. The signs of the existing
   edges are different. The absolute face contrast is $2+st$, either
   three or one. If all approve, only the first permits a release.
   It pays one unit to **15**. Neither 1 nor 5 gets a payment.
2. Offer the 1→5 moving setting. On a release the 1–5 edge now reads
   $t$, so the move refunds one unit. Without release it costs one
   unit. At the floor, 5 can accept the refund and cannot pay its
   share of the cost. A wait at 15 alone is enough to remove the
   effect. The two endpoints keep the same prices and record a ready
   mark on that control face just as on the released face.

Observer 5 can score a hit from its own incoming sign on the second
question. The earlier face answers and signed link are used to
explain the hit. There is no selection on approval during these
two questions. With a spare half at 5 both movements are affordable.
In that control the destination's **next** ready probabilities after
a move with the face approved are .889031 for a refund and .946369
for a debit, because the carried price is 4.5 or 3.5 respectively.

## Forecast and measurement

On the upper hands the face outcomes leave the subsequent approval
probabilities at 1 and 5 unchanged. Write $d(Q)=\exp[(\gamma-Q)/16]$
as in the previous test. The probability of a hit at the floor in
the first arm is $d(4)^2d(3)^3$ for the face times $d(4)d(3)$ for
the move. In the second it is zero. With a spare half both arms have
probability $d(4)d(3.5)$, including when the face fails.

| Spare halves at 5 | $st$ | Forecast per 1,024 | Predicted count interval | Hits, $t=+1$ and $t=-1$ | Total |
|---:|---:|---:|---:|---:|---:|
| 0 | +1 | 718.28 | 673–762 | 360 and 349 | 709 |
| 0 | −1 | 0 | 0 | 0 and 0 | 0 |
| 1 | +1 | 888.89 | 855–921 | 440 and 441 | 881 |
| 1 | −1 | 888.89 | 855–921 | 447 and 450 | 897 |

Intervals use the binomial tails .01/8 and 1−.01/8, giving at least
99% simultaneous coverage over the four counts. The [script](relay.py)
uses 512 trials at each setting, with seeds `[202612220131, spare, s+1, t+1]`.
The archive groups trials by spare, $s$ and $t$. Each answer list starts
with the outcome, then ready bits in actor order and any work and phase
answers. Every trial starts at the selected arrival. The two offered
settings are supplied.

The same event has positive probability under the ordinary lottery.
After preparation require that the first questions of all five homes
coincide on this setting. Then the next questions of 1 and 5 must
coincide on the moving setting. Every other record scores zero. The
setting factors are $1/90$ and $13/250$ after summing outside offers.
At the floor the resulting probability is .000405280 for $s=t$
and zero for $s=-t$. These are **calculated free probabilities**.
The table measures the two prescribed settings.

The two follow-ups serve different purposes. The first-flight bound
uses an unconstrained first direction. Here a specific preparation
and a local repair make a later direction available. These establish
a history-dependent accessibility effect at matched clock rates.
They supply neither an independent mechanical momentum nor a physical
range law.

~~~sh
python -m model.candidate_laws.duet.openwave.impulse.further
python -m model.candidate_laws.duet.openwave.impulse.relay
~~~
