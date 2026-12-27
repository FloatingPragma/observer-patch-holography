# Can both directions of one contact carry the fresh reading?

**Yes, with a different memory update in each direction.** After two positive reports, a fresh question chosen on one face gave .7893 against .7805 predicted. Its lower limit .6992 exceeds the best ordinary signed reset value .6315. Changing the direction also changed one intermediate reading from −.4979 to +.7890. Those two predictions distinguish the updates before a second sign can hide the difference.

[Plan](PLAN.md) · [Derivation](PROOF.md) · [Service](law.py) · [Readers and audit](trial.py) · [Counts](counts.json) · [Checks](test_alternating.py)

The [routed variant](ROUTED.md) removes the supplied matching. A second-page sign predicts a later comparison four contacts away. Repeated sharp questions also impose a bound on how long an input distinction can last.

Experimental variant of Janus Balance. Janus is the reference candidate and the final law is unknown. This is a new local instrument for OPH-03 through OPH-05. The [ordinary service](../FRESH.md) still fails the fresh comparison.

## 1 · What crosses

Two reports start at port 1 on every [matched pair](../odds.py), one from each end. Each home continues its neighbour's preceding report. The two histories cross on every exchange. The first direction in the proof is from the lower address. The matching, this convention and the input port are supplied.

For a weak question the request is $(0,-1)$. Two sign pulses encode the answer as their product. A positive first pulse asks for a fresh uniform sharp question next. A negative first pulse continues the weak questions. These orientations are fair and independent of the product. A sharp reply starts the next sequence from its signed port. Both copies contain the request, pulses, returned product and address. The only history needed to compute an answer is the last signed starting port, the initial direction, the signed count of intervening weak products and whether the next question is sharp. The [proof](PROOF.md) gives the arithmetic.

There is no shared private draw. Each home uses its own sent and received pages. The [ordinary delivery service](../../janus_exchange/law.py) stops asking after all opening reports are covered, then makes the last delivery. Every dependency of the new memory is on earlier local pages and direct receipts. Induction therefore gives the same answer for each eligible page under every service order. On these charts the common covering distance is finite and a least advanced unfinished home can progress. These facts give settlement independently of the sign choices.

## 2a · Fresh questions

The two possible directions are fixed before the first answer. A fresh request on 10 after a minus distinguishes them. If the original conditional table had been used directly for the local update it would have predicted −.8472 on both. That operation [fails complete positivity](PROOF.md) even though its conditional probabilities are valid.

The [receipt](counts.json) covers 256 complete 80-home releases. Negative counts come first. The first six scores distinguish the reports by the home sending the opening. The last three pool both directions. Each uses only the first passage from the specified opening and retains every eligible reading. Positive signs on two consecutive weak questions give the axis and face conditions. An opposite pair gives the cancellation condition.

| Score | Number | Prediction | Mean | Radius |
| --- | ---: | ---: | ---: | ---: |
| Opening from lower | 10,240 | .4472 | .4621 | .0340 |
| Opening from higher | 10,240 | .4472 | .4352 | .0340 |
| Minus then 10 from lower | 237 | .8472 | .7890 | .2229 |
| Minus then 10 from higher | 235 | −.4472 | −.4979 | .2239 |
| Two products from lower, multiplied | 5,040 | .4211 | .4313 | .0484 |
| Two products from higher, multiplied | 5,135 | .4211 | .4325 | .0479 |
| Fresh axis 1 | 505 | .8090 | .8257 | .1527 |
| Fresh face 0, 1, 5 | 1,452 | .7805 | .7893 | .0901 |
| Axis 1 after cancellation | 227 | 1 | 1 | .2278 |

The [planned](PLAN.md) simultaneous 95 percent radii are rounded up. Across first passages the indexed draws use disjoint home and page addresses. Under independent ideal tickets each selected score has the same conditional distribution given its membership. Overlap between scores is allowed. Seeded runs are reproducible checks of the implementation. All nine predictions fall within their bands. All 227 cancellation checks return the positive sign.

## 2b · What the partners know

Both partners recover both complete histories using their respective sent reports and direct copies. The [audit](trial.py) reconstructs each trajectory in chronological order using the conditional table and a reflection, without cancelling opposite signs or calling the service update. It verifies private pole selections by a separate interval comparison, checks the probabilities of the same compiled rational rules, and compares all reports, relays and terminal deliveries. All three orders give identical books at the first booking. The [tests](test_alternating.py) also check both sizes, every reachable count and every native sharp question.

This realizes the specified local response in a classical protocol. The matching, memory design, sign calibration and ticket assumptions are supplied. The new response is derived from the chosen instrument constraints. Agreement with the two calibration rays is therefore an input. Subsequent comparisons test consequences and the implementation. These messages do not provide independent spacelike choices, a clock, propagation through the whole sphere or an identified particle.

~~~sh
python -B -m model.candidate_laws.janus_balance.alternating.trial
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_balance/alternating
~~~
