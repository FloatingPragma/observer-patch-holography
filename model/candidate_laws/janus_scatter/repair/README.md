# Can we remove the dependence on the input axis and still date a reply?

**Yes, for a position among registered exchanges.** In the Routed control of Janus Scatter, two groups on 80 homes pooled their directional readings and found the unique correct date in 2,342 of 2,560 comparisons. With the wrong openings they found it in 235. The date is a position on a sequence of receipts. Elapsed proper time remains open.

The [first comparison](../SHARP.md) showed that inserting a certain repeat and passing the answer to a peer can change a later reading. The [second](../AXIS.md) showed that the next route reveals an input axis hidden from single comparisons. Here we test both proposed corrections on the same settlements. Janus is the reference. These are experimental controls of Janus Scatter. The final law remains open.

[Plan](PLAN.md) · [Local operation](../law.py) · [Collider service](../launch.mjs) · [Counts and digests](results.json) · [Entropy comparison](PROJECTION.md) · [Tests](test_repair.py)

## 1 · What is changed?

Keep the ordinary openings, contact order, six pages per active word, [sign transport](../CAPACITY.md) and stop by coverage followed by the final receipt. On 20 homes there are five active entries per home, on 80 eleven. Compare the original with two controls.

* **Scatter** keeps the original private flag, orientation test and positive hand.
* **Reset** asks both questions using fresh [Janus probes](../../janus/SPEC.md#one-exchange). The first signed answer is the sole directional input to the second question. Keep the original route rule.
* **Routed** uses Reset's comparisons. Use the product of the three entering sign labels for the first route. For each later route take the majority of the three second pages' second signs on the preceding word. This is the [route forced](../AXIS.md#which-route-is-left-if-the-lotteries-must-agree) if independent equal lotteries over opposite directions must be interchangeable in the joint reports and the old tie decisions are kept.

Both controls choose probe axes with [one stopped counter](walk.py), using [fair draws and a stopping rule](PROJECTION.md#why-the-service-realizes-the-constraint). Orient the private probe to give the second sign specified by the mask. The two signs are the responses of the input and the question to this probe. The questioner multiplies them and sends the verdict back. The [calculation](PROJECTION.md) derives the page probabilities and gives conditions under which a weighted entropy comparison selects the new record law.

All arms share the opening words at each booking. The controls share the fresh questions and private probe draws. The original uses a different draw sequence after opening. Each arm executes all exchanges, including the contacts carrying copies. The three arms gave the same digest of decoded signs across all receipts on each chart. The complete books differ.

## 2a · What the corrections do

The first reading is the change in positive fraction on one [oblique question](../SHARP.md#a-test-without-operator-assumptions) after repeating a certain answer and passing it to a peer. The second is a signed [route score](../AXIS.md), testing whether two groups of input axes with identical single answers still predict different next routes. The last column replaces the route by a comparison of three directions. The three directions are extracted by contact using the delivery tags. Only the directions enter that comparison.

| Homes | Service | Change after repeat | Route score | Direction score |
| ---: | --- | ---: | ---: | ---: |
| 20 | Scatter | 0.09395 ± 0.07866 | 0.22805 ± 0.09169 | 0.09115 |
| 20 | Reset | −0.01187 ± 0.07903 | 0.23390 ± 0.09150 | 0.06108 |
| 20 | Routed | −0.01379 ± 0.07890 | 0.00475 ± 0.09150 | −0.00128 |
| 80 | Scatter | 0.07458 ± 0.04301 | 0.20701 ± 0.08096 | 0.08593 |
| 80 | Reset | −0.00146 ± 0.04315 | 0.21873 ± 0.08107 | 0.06832 |
| 80 | Routed | 0.00229 ± 0.04266 | −0.01969 ± 0.08107 | −0.02667 |

Reset removes the change after a certain repeat in the probability law. Both comparisons use just the signed direction $m$ on the repeat path and on the immediate path. The orientation vote still depends on the earlier input. Routed removes that dependence as well. Conditional on the opening labels, all fresh sign masks and routes are independent of directions. An equal mixture of either orientation of an input port gives the same first-answer distribution for every axis. All subsequent directional reports depend on that input through that answer alone. Earlier input pages and their copies are expressly excluded.

The [planned bounds](PLAN.md) cover the first two readings jointly at 95 percent under ideal draws. All twelve results agree with the predictions. The direction scores are descriptive. No finite failure to detect a difference proves equality. The equality here follows from the conditional law.

## 2b · A forecast with the date hidden

Use the [disjoint groups](../PANELS.md), with 10 or 40 homes each. The first member of each group reads the opening signs from the copies delivered by settlement. The two reconstructions agree. A forecast starts only from these signs and the public contact chart. Propagate the reversible sign rotations to give $U_h(j-1)$, the product entering home $h$ one entry before candidate date $j$. Neither the actual date nor any later sign enters this calculation.

At the selected entry each member provides its three incoming signed directions $p_i$ and fresh first replies $a_i$, each in contact order. There is one common entry position within the group. The [reader](dates.py) removes all other fields, including the route and receipt number. Set
$$
B_\pm=\prod_k (1+p_{k\mp1}\cdot a_k),\qquad X_h=\frac{B_+-B_-}{B_++B_-}.
$$
The three preceding second signs are pairwise fair with product $U$. Their majority has mean $-U/2$. Condition on the preparation and the past through entry $j-2$. Given the preceding inputs and route, each home's fresh masks at $j-1$ are independent of the directions issued then. They do not affect the sign triples delivered on the next entry because the code cancels the masks. The incoming directions at $j$ consequently leave the independent route probabilities unchanged. The new first requests and probes use fresh draws. Relative to a fair route, the conditional log score of this group is
$$
L(j)=\sum_h\ln(1-U_h(j-1)X_h/2).
$$

Try all dates from 2 through the last active entry separately for each masked reading. Accept only a unique maximum, counting differences below $10^{-10}$ as ties. The reader receives no other date's score or measurement. Replace the forecast openings by those from the next booking cyclically for a control.

| Homes | Openings | Comparisons | A correct | B correct | Both separately correct | Pooled correct | Pooled ties |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | Same | 3,072 | 1,769 | 1,761 | 1,026 | 2,190 | 5 |
| 20 | Next | 3,072 | 728 | 763 | 168 | 773 | 8 |
| 80 | Same | 2,560 | 1,868 | 1,841 | 1,353 | 2,342 | 0 |
| 80 | Next | 2,560 | 239 | 258 | 22 | 235 | 0 |

Separately sum scores across releases at each fixed true date. Each group has to beat every wrong date, a fair route and the fixed positive sign rotation at the true date. At date 2 that rotation makes the identical forecast and remains tied. The other 256 comparisons all passed. The smallest leads were 419.63 on 20 homes and 530.67 on 80 against $\ln5120\approx8.54$. At each true date a rival's conditional likelihood ratio has expectation one under the generating rule. Across independent bookings the product retains that expectation. The chance of any rival winning by that threshold is at most 0.05. This bound does not require independence between dates. The table counts correlated comparisons on the same bookings.

On a single release, pooling can hide disagreement. On 80 homes both separate groups got the correct date in about 53 percent of the comparisons, against 91 percent with pooling. The opening is available by settlement. This is retrospective identification from a registered preparation. It supplies neither a common physical origin of time nor the duration of a processing wait. The [whole-screen memory bound](MEMORY.md) limits sensitivity to opening directions even when pooling all paths. The detectable date comes from signs influencing later routing. It establishes no free particle or mass.

## Replay

Set `KERNEL` as in the [Scatter replay guide](../README.md#replay). From the repository root run

~~~sh
m=model.candidate_laws.janus_scatter.repair
python -m "$m.trial" "$KERNEL"
python -m "$m.trial" --report
python -m pytest -q model/candidate_laws/janus_scatter
~~~

The [reader](trial.py) checks complete Collider books against Python settlement on every release and checks deliveries, sign paths and votes. The Python ready order cycles by booking. The [archive](results.json) gives SHA-256 digests of complete books, openings and sign paths in booking order. The report uses that archive. Compare counts and digests exactly and scores to rounding. Each date table gives the two groups’ unique correct and tie counts, pooled correct and tie counts and the number both found independently. The final score column is the fixed rotation at the true date. The [repeat](../SHARP.md) and [axis](../AXIS.md) readers give the other count formats.
