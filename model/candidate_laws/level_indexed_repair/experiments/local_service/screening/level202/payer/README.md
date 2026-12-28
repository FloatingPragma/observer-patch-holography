# One observer can require funding at a particular source

**Observer 0 received 9,545 payments in both preparations. In one, its book requires at least 15,811 units of funding at station 3. In the other, it requires at least 13,331 units at station 7.** It counts the neighbour named on each incoming ticket. No source label, grant total, collector count or second observer's reading enters this test. Observer 5 must continue to hold its receipts as part of the same instrument. [Gate measurements](../README.md) · [Mixed-source exposures](../mixture/README.md) · [Certified readings](readings.json)

| Preparation | Receipts at 0 from 3 | Receipts at 0 from 7 | Required funding with arbitrary opening doors | With earlier door calibration |
| --- | ---: | ---: | --- | --- |
| Sole source 3 | 9,279 | 266 | ≥15,811 at 3 | ≥16,109 at 3 |
| Sole source 7 | 267 | 9,263 | ≥15,737 at 7 | ≥16,069 at 7 |
| Mixed 7 and 18 | 303 | 9,242 | ≥13,331 at 7 | ≥13,663 at 7 |
| No funding | 0 | 0 | 0 | 0 |

The sole-3 and mixed readings both end at 0’s credit **11,501**, starting from 1,956. Either service order of the simultaneous mixture gives the same payer counts. The amounts are **units of admitted work**. One grant operation can admit many units. In the mixed control a single admission at 7 supplied 15,182 units. Each lower bound permits arbitrary additional nonnegative funding at any of the 6,424 forwarding sites. It requires a single cleared exposure, the same measured contacts and the registered waiting instructions. It does not identify every source or the exact budget.

### Why counting the payer changes the inference

During such an exposure 5 makes no payments. Thus a ticket reaching 0 must come from 3 or 7. Give a terminal payment the value 1 if it reaches 0 through the selected neighbour, zero otherwise. Count arrivals at the original collector and at 5 as zero. Assigning these values changes only how a completed terminal receipt is scored. Both waiting sites still make zero issues and each original payer follows exactly its former sequence of paid doors. No receiver is added or diverted. The two harmonic functions on the forwarding sites then predict the two door counts separately up to a bounded finite remainder. The [direct solver](direct.py) solves those two grounded equations. Adding the two solutions recovers the enclosure for the earlier total at 0.

The ratio of the 3-door and 7-door values is largest at **3**; the runner-up is **10**. For the inverse ratio it is largest at **7**, followed by **16**. The cold reader certifies both rankings at every eligible site using the positive barrier and integer residuals of the rounded solutions. As a result, the number of receipts from 3 minus **17.91723** times the number from 7 has a nonpositive harmonic score for every source except 3. Subtract the worst allowed positive remainder from the observed score. Dividing what is left by the certified upper score per unit admitted at 3 gives its minimum funding. Interchanging the payers and using **17.79431** gives the bound at 7.

Over three successive issues at any forwarding site, all three door differences cancel. There is at most one remainder per forwarding site over the **whole** exposure, including every source. At the two final incoming doors the boundary values depend on the payer; using a single value for all arrivals at 0 would erase the distinction. Earlier site books can identify the initial direction at each site and tighten the one-sided remainder. The first column of lower bounds uses none of that information. [Shared accounting argument](../mixture/README.md#finite-implication)

Run `python3 -IBS check.py` to verify the enclosures, every site's score and the original matched payer/receiver words. Run `python3 -IB direct.py` to repeat the sparse solve. All gate books come from the existing native preparations. This is an inference about admitted work on this aperture; it supplies no physical distance or force calibration.

The finite counting and source-support implications are formalized as `distributed_bound` and `necessary_support`. [Lean proof](../../TwoGateCount.lean)
