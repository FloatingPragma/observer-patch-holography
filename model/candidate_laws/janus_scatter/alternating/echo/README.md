# Can a previously blind observer now predict a distant report?

**Janus Scatter · Echo and Relay controls · 80 homes.** Homes 25 and 40 each identify the two tested launches at incoming address 0 and predict their final two addresses. The previous [alternating service](../VISIBILITY.md) gave each of these homes exactly the same direct record distribution for the two launches under ideal draws. All three services send the occupied contact along the same path. What changes is how a turn in the directional comparisons affects later turns at other homes.

The extra memory helps on the wider comparison. Each reader identifies 321 of 480 Echo launches uniquely, against 268 of 480 for Relay, when either service is possible. Neither identifies all launches alone. The simpler rule also passes the two address 0 cases. The final law remains open.

[Plan](PLAN.md) · [Local service](../../law.py) · [Forecast](forecast.py) · [Releases](results.json) · [Checks](test_echo.py) · [Two reconstructions from ordinary records](CHART.md)

The [first response test](RANGE.md) compares Echo with a nonlinear control, Agreement. The latter recovers a reciprocal contact count across all tested launches at a cost in erasure recovery.

## 1 · What information must survive?

Retain the [tag rule](../COST.md), page comparisons, copying and coverage stop. Replace only the choice of turn $\delta$ that assigns the comparison pages to contacts. The old majority depended on the author's own preceding second masks. Ask instead whether an author can reconstruct one missing incoming sign or neighbour turn if all the others, its own memory and the resulting turn are known. Also require recovery of the older own turn from the later two and those same inputs. A uniform turn in the absence of occupied inputs must persist for either initial orientation.

In this class the inputs are two preceding own turns $a,b$ in chronological order, the three latest neighbour turns $c_i$ and the three incoming contact signs $s_i$. All have values in $\{-1,+1\}$. The requirements force
$$
\delta=a b\prod_i c_i s_i .
$$
Indeed, holding everything else fixed, flipping a recoverable bit must flip the output. Divide the output by $a\prod_i c_i s_i$. This removes dependence on all seven recoverable bits and leaves a function of $b$. With uniform turns $a=b=c_i$ and positive $s_i$, that product is positive. Persistence fixes the remaining function to $b$. This is Echo. Start both memories and the opening turns positive. These choices of inputs, erasures and initial readings are design assumptions.

For Relay, remove both own turns and the local reverse requirement. The same argument gives $\delta=\prod_i c_i s_i$. Allowing just the latest own turn as an extra argument cannot change this result. Uniform persistence forces its remaining function to be constant. Consequently a single own turn cannot supply the stated inverse. All three services use the same number of pages.

The inverse refers to arbitrary assignments of turn memory and known contact signs. It does not undo a directional comparison. Even on this restricted question Relay has a problem. The [binary adjacency calculation](algebra.py) gives rank 16 on 20 homes. On 80 homes it has full rank but recovering one old bit needs 35 reports out to eight links at 60 homes and 33 reports out to six links at the other 20. Each row of the inverse is unique on this full input domain. Echo uses the preceding own turn, the three neighbour turns and the local input parity. This explains the cost of insisting on local recovery.

## 2a · What the two observers see

Supply the chart, a single isolated launch and the alternatives Echo and Relay. The reader knows neither the launch contact nor the initial tag. Each observer uses its own turns on entries 1 through 10 and the turns received directly from two neighbours on receipts 2 through 10. Remove their shared neighbour 44. There are then no common authors in the two lists. The observers can have common causes. Neither sees any individual pulse, tag, opening copy or later entry in this comparison.

For each alternative propagate the sign path and predict the resulting turns on the chart. Retain every matching alternative among $2\cdot240\cdot2=960$. On the actual [settled books](trial.py) each observer identified the service and launch uniquely for both tags at address 0 under both services. The forecast for receipts 11 and 12 was 237 then 229 for the negative tag and 223 then 231 for the positive tag. Both were correct. Neither launch visited either home or any of its neighbours.

The first addresses were selected before the releases. Over the whole catalogue each reader has 159 ambiguous Echo launches and 212 ambiguous Relay launches. Up to 98 alternatives remain for some readings. All sets retain the true service and launch. In a separate calculation with the service fixed to Echo and all neighbours retained, none of 3,160 pairs of readers separates all 480 launches by receipt 8. At receipt 9 exactly 160 pairs do. This comparison pools records after collection. It assumes no communication between these readers during the release.

## 2b · Do the turns affect new directional answers?

Fix the incoming address to 0. Keep both services and both initial tags possible. Each home now uses its own readings alone. For each of entries 1 through 10 the extractor retains three incoming signed directions and the three new first directions in contact order. It uses envelopes for sorting. The detector gets no routing labels, pulse signs, copied openings or neighbouring turns.

For the two possible turns multiply the three comparison likelihoods at an entry. Accumulate their log ratio over 64 repeated preparations. With a zero likelihood, exclude that turn. A tie or exclusion of both would fail. Each row below gives the sequence recovered from the directions. One means a negative turn. The final column is the independently withheld next bit.

| Reader | Service | Tag | First ten | Next |
| ---: | --- | --- | --- | ---: |
| 25 | Echo | − | 0000110110 | 0 |
| 25 | Echo | + | 0000110010 | 1 |
| 25 | Relay | − | 0000100110 | 0 |
| 25 | Relay | + | 0000100001 | 0 |
| 40 | Echo | − | 0000001000 | 1 |
| 40 | Echo | + | 0000000111 | 0 |
| 40 | Relay | − | 0000001011 | 0 |
| 40 | Relay | + | 0000000100 | 1 |

All 80 decisions agreed with the turns. Each observer could identify the service and tag from the four alternatives and predict its next turn and both withheld addresses. The [earlier calculation](../DIRECTIONS.md#how-repetitions-recover-the-path) gives $\mathbb E X^2\ge3/8$ under the equal mixture of the two turns. Here the turns are fixed by the preparation, so the two densities relative to that mixture are $1\pm X$. Their affinity is at most $\sqrt{5/8}$. This applies because conditioning on the turn history leaves the directions at each entry independently uniform across slots. The histories depend only on sign transport. With independent ideal releases, the probability of any wrong decision or tie is bounded by $80(5/8)^{32}<0.000024$ using the square root of the rival likelihood ratio and a union bound. Allowing a log margin of $10^{-10}$ multiplies this bound by $\exp(5\cdot10^{-11})$.

## Can one home learn the update?

[Plan](INDUCTION_PLAN.md) · [Learner](induction.py) · [Counts and tables](induction.json)

Give home 0 only the eight listed input bits and the subsequent turn on ordinary 20-home settlements. Across 2,048 bookings it saw 6,144 contexts from entry 3 on. All 256 possibilities occurred, at least 13 times each for Echo and eight for Relay. No context had two answers. In the Echo table changing any one input flipped the answer in all 128 pairs for that input. In the Relay table changing either own turn never changed the answer. Each of the other six inputs flipped it in all 128 pairs.

Freeze the inferred tables. In 128 fresh 80-home bookings each table predicted all 92,160 turns from entry 3 onward for its service. Without the older own turn, even choosing the better output separately for every author, entry and remaining seven-bit context **after** seeing the answers costs at least 15,004 errors on Echo. The corresponding count on Relay is zero. This excludes the shorter input list on these records. Extra readings could convey the missing information. Fitting the update of a service whose inputs are supplied is a check on what an observer can recover.

## Replay

Set `KERNEL` as in the [Collider guide](../../README.md#replay). In the repository root run

~~~sh
m=model.candidate_laws.janus_scatter.alternating.echo
python -B -m "$m.trial" "$KERNEL"
python -B -m "$m.induction" "$KERNEL"
python -B -m "$m.chart" "$KERNEL"
python -B -m pytest -q model/candidate_laws/janus_scatter/alternating/echo
~~~

Compare parsed JSON with the linked files. Each program checks all Collider books against Python settlement with ready order cycling by seed. The hashes cover canonical lines with a trailing line feed per booking. Opening hashes cover the bytes in home order within booking order. The first file gives histograms of alternative counts for 25 then 40. Direction rows give home, tag, ten bits as an integer with the earliest bit lowest, next bit and final two addresses.

The observations establish a response of this service. An entry index is a local order label. These experiments supply no calibrated duration, source stress, curvature, particle identity or mass.
