# Can the observers recover the contact surface without seeing the map?

**Two surveys give the same graph on both sizes.** One uses angular records of deliberately paired observers. The other uses unrestricted openings and tests every possible triple of neighbours. On fresh launches the recovered graphs predict every local signal sequence, including the failures of the shortest signal to arrive.

This uses the [shared turn variant](SHARED.md) of Janus Interval. Janus is the reference candidate and the final law is open. The result identifies a finite surface of contacts within the supplied protocol. Its physical interpretation as a field in two spatial dimensions and the recovery of depth remain open.

[Plan](SURVEY_PLAN.md) · [Readers](chart.py) · [Experiment](survey.py) · [Results and digests](survey.json) · [Checks](test_survey.py)

## 1 · What is hidden?

Permute the authors' names. Pool each author's own answers under the new names. Give neither reader a contact list, the authors of incoming messages, the simulator order or a coordinate. The readers know the rule. They can match successive words and compare the six request axes across authors. The opening sign convention, frame comparison and the ability to collect readings are supplied. No individual journal is claimed to contain the pooled data.

For each reply after opening record the previous second question axis and the [local angular contrast](SHARED.md#2a--what-the-angular-detector-sees). If the answer is the opposite of the proposed pointer, that proposal is impossible. In the contrast notation, a negative orientation with slot difference $d$ excludes a cumulative turn of $d$ places modulo five. Keep every other possibility. The readers do not see the pointers' current places.

## 2a · Two ways to infer the contacts

**Paired preparations.** Use six settings with one fixed active partner per home. The preparer knows the chart. The reader receives no products or list of possible matchings. For each unordered pair start at zero and add one whenever the two reported axes differ. Test this count against both ends at every position. Retain the pair only when neither end contradicts it. A genuine partner always survives.

A false pair has two distinct true partners. The three comparisons, two true and one proposed, form a path on four vertices. For independent uniform axes the three change indicators are independent with probability $5/6$ each. Reveal the axes from one end along the path. At each new vertex the conditional probability of a change is the same for every earlier choice.

To bound errors track the two true counts minus the proposed one modulo five. Start at $(0,0)$. For true changes $X,Y$ and proposed change $Z$ add $(X-Z,Y-Z)$. An axial opening pointer, probability $1/6$, cannot exclude a turn. An oblique one excludes the proposed count with probability $(1-\cos(2\pi d/5))/15$ at difference $d$, by conditioning the contrast distribution on an oblique pointer. Keep the two opening types fixed throughout each release. The product of the two survival probabilities weights each transition. This calculation integrates over fresh first answers, independently of the second requests driving the next step.

Sum the remaining probability $p$ after five or eleven comparisons. For $r$ releases the chance of any false pair in any setting is at most $3n(n-2)p^r$ by the union bound. The [integer calculation](test_survey.py) rounds upwards. With 52 releases per setting on twenty homes the bound is below 0.0047. With 24 on eighty it is below 0.0007. These probabilities assume fresh ideal draws. The seeds reproduce the actual records.

**Unrestricted openings.** In this survey each author also reports the first-sign product of the preceding word. For each possible contact compute the prescribed reversals from those earlier products, including the correction for alternating disagreement. Its contribution is the number of reversals with unequal request axes. At each reading add contributions from a proposed triple modulo five. Reject the triple only for an impossible angular answer. No later product is used to score that answer.

For speed keep one bit per reading in five sets, one per forbidden total. For each choice of a first and a second contact subtract their contributions from these totals. A third contact survives exactly when it never contributes a forbidden remainder. A [separate check](test_survey.py) compares with direct scalar enumeration. The test uses 96 free launches per size. The uniqueness findings apply to these records. They give no guarantee on arbitrary openings.

| Homes | Triples per home | Homes with one surviving triple | Pairs per setting | Distinct contacts |
| ---: | ---: | ---: | ---: | ---: |
| 20 | 969 | 20 | 10 | 30 |
| 80 | 79,079 | 80 | 40 | 120 |

Every recovered contact occurs in exactly two of the six pairings. Their union is exactly the graph from the unrestricted launches. Neither survey used the other's result. The ordinary delivery addresses would reveal contacts directly. Withholding them tests whether the angular responses are consistent with that same structure.

## 2b · From the recovered graph to predictions

The graph is connected, simple and reciprocal, with three contacts at each vertex. Fill all simple five- and six-cycles by disks. At each vertex every pair of incident edges then bounds exactly one corner. Thus the link is a triangle and every edge belongs to two faces. This gives a connected closed surface with Euler characteristic two, hence a sphere. On twenty homes it has twelve pentagons. On eighty it has twelve pentagons and thirty hexagons. Filling these cycles is a reconstruction choice. The test supplies no proper area or length.

On a separate unrestricted opening per sender, inject the [orientation signal](PAIRED.md) at reply one. Start from the inferred graph and the opening products available in the delivered copies. Calculate the complete local comparison sequence as the difference of the two binary solutions with and without a pulse. No receiver's signal reading is used as input. For an independent prediction on the shortest front, count shortest paths modulo two to each direct neighbour one contact nearer the sender. Each odd count gives one changed incoming report at local position one plus the graph distance. Earlier reports must agree with silence. Even counts can hide a signal completely.

| Homes | Local sequences checked | One changed report | Two | No early change | Later change among those | Silent throughout among those |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 400 | 300 | 60 | 20 | 0 | 20 |
| 80 | 6,400 | 4,080 | 1,080 | 1,160 | 1,011 | 149 |

The sequence check includes the sender. The incoming counts omit it. All predictions matched the held readings. These are exact checks within each settlement. The counts share inputs and are not independent samples. The final comparison with the withheld map confirms every recovered edge. In particular a missing early signal alone would overestimate a distance or falsely exclude a path.

The [replay](README.md#replay) checks all direct reports and opening copies in Python and independently reconstructs the authored streams in the Collider.
