# Reading the order after cancellation

**On 26 new simulated releases, observer 3 distinguished two orders of
the same contacts from its later prices and replies alone.** It called
the slower response zero times in thirteen grouped preparations and
three times in thirteen interchanged preparations. The simpler payment
count tied at 12 of 13 in each arm.

[Preparation and controls](MATCHED_ORDER.md) · [Archive](order_clock.json.gz)
· [Native generator and separate reader](order_clock.py)

## 2a · Direct comparison

Use the 26 holds at 0, positive opening sign, and strict sense −1 at 4
(setting 1 at 3). The two controlled sequences are $A^{13}B^{13}$ and
$A^7B^6A^6B^7$ in time order. Ask once on face 0 with recipient index 2
as a marker. Supply the 1→2 reserve offer, moves 0→4 and 2→3 and the
final 3–4 contact, in that order. Repeat the holds, transfer, moves and
meeting until approved. Retain every attempt. **Keep all displaced and
terminal outcomes** and use none of them in the decision. After the
meeting run the unmodified proposal lottery to the stopping event at 3.

Home 3 starts on its first question after the meeting. It sees incoming
reserve $Q$ and its own ready or wait reply. Each ready adds a tick
even when a partner waits. Begin with $L=1$. Set

$$
d=\exp((\gamma-Q)/16),\qquad t=\exp((1-Q)/16).
$$

Multiply $L$ by $t/d$ on ready and by $(1-t)/(1-d)$ on wait.
Call T on reaching 4096 and D on reaching $1/4096$, stopping on the
first crossing. On 13 independent preparations of the same arm, call
the order interchanged if any copy reports T.

| Preparation | T calls | Ready ticks to decision | Questions to decision | First face paid |
|---|---:|---:|---:|---:|
| Grouped | 0/13 | 102–223 | 104–238 | 12/13 |
| Interchanged | 3/13 | 69–328 | 85–357 | 12/13 |

The last column is a separate comparison. Both groups had a face-0
question before the decision in every run. The decision uses no such
requirement.

## 1 · Why the error is bounded

The [turn calculation](matched_order.py) gives tag 4 with certainty on
the grouped opening. For the interchanged opening the probability of a
different tag exceeds .612. Each of those other tags is an equal mixture
of T and D for the subsequent passive comparisons. Hence the T weight
at 3 is zero or greater than .306. The exact zero depends on the undo
setting. A fair unreported setting needs a [different test](MATCHED_ORDER.md).

After the meeting every load is single. Local rotations and all ready
and wait effects preserve the two sectors. Transfers move reserve alone.
Under D the conditional ready probability is $d$. Under T it is at most
$t$ since every triplet score is at most one. These statements condition
on the past and current offer, before the new bit, at the actual price
on that history. Consequently $L$ is a nonnegative martingale under D
and $1/L$ a nonnegative supermartingale under T. The latter follows by
substituting the largest T probability into the increasing affine
expectation of the reciprocal multiplier.

The [work ledger](FLOOR_PAIR.md) bounds $Q$ between 3 and 5. Both
multipliers have bounded logarithms there. The expected log increment
is uniformly negative under D and uniformly positive under T, bounded
away from zero by the two Bernoulli relative entropies on that price
interval. Stopping at a boundary or question $n$, the expected number
of questions is thus bounded by the maximum absolute stopped log value
including overshoot divided by the minimum drift magnitude. Letting $n$
increase gives almost sure termination. The ordinary lottery addresses
3 infinitely often almost surely.

The maximal inequality bounds either wrong boundary by $1/4096$.
On the entire 13-copy decision the false alarm probability is at most
$13/4096=.003174$ rounded up. The miss probability is at most
$[1-.306(1-1/4096)]^{13}<.008676$. These are conditional model error
bounds for distinguishing these two preparations. They do not give
a significance level against arbitrary alternative physics.

## 2b · What was delivered

The receipt contains the opportunity kind, address, choice, ready mask,
outcome and any later work and phase answers in the [flight format](../calorimeter/flight.py).
The extractor verifies the supplied prefixes and the changes of load,
reserve and seam on every approved contact. A second calculation reads
the clock from the post-meeting list at 3 using interval arithmetic.
The total is 31,343 proposals. Both the generation and the independent
read use the same opening and fixed decision. Seeds use 202612220828,
the arm index and the copy index from 0 to 12. Run from repository root.

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.order_clock
python -B -m model.candidate_laws.duet.openwave.radar.order_clock --replay
~~~

Observer 3 was present at the meeting. Later local memory suffices for
this comparison. The result establishes no distant propagation time,
spatial rotation, spin quantum or clock rate for a moving body.
