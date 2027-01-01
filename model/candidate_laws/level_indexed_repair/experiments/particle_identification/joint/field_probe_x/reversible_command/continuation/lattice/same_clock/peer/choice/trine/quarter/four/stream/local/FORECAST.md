# What 0 predicts before opening the other books

**2a and 2b · [Work replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=phase-price) · [Protocol](PLAN.md) · [Frozen forecast](forecast.json) · [Unseen opening](challenge.json.gz) · [Original trials](books.json.gz)**

Observer 0 used its first 1,422 entries on bounded Level 202 to forecast three possible continuations. Every forecast entry matched. The same fit predicted what it would cost to complete four later jobs, including a difference of one unit between two preparations.

## Learning the counter locally

The [original counter](../README.md#the-counter-from-local-books) needed pooled records from 21 workers. Give 0 the contact tree and cyclic doors, its receipt priority, one resident per station and continuing payment from 7. Withhold the opening seed, initial doors and other books. An **entry** is an issue or receipt. A **mark** is specifically a receipt from 7. There is one per intake here. The first following issue closes the group for the reader.

Before the grants each passive worker receives at most three payments per intake and spends them all at its next opportunity. Observer 0 learns its own first door from its first issue. Given 0’s payments into each branch, the [reader](identify.py) checks each branch separately. It tries all $3^{10}$ openings and discards those disagreeing with a return or its absence in the ordered intake. Two different offset contributions on either branch would give two full offsets by holding the other branch fixed.

The [weights](../read.py) satisfy $3h_i-\sum_{j\sim i}h_j=43N[i=0]$ with $N=524288$, $h_0=10448955$ and zero weights at 7 and collection. For cyclic destinations $a,b,c$ give the next door 0, 1 or 2 the report $0,h_i-h_a,h_c-h_i$ respectively. Their sum over workers at opening is the offset modulo $N$. Each issue changes its report by payer weight minus recipient weight. Add the weight of each surplus unit and recipient weight of each outstanding payment. Internal transfers now preserve the sum. A payment from 7 adds $h_0$. A grant at $i$ adds $h_i$ once it enters the causal past. The [audit](audit.py) reconstructs this independently from the last issues, signed balances and outstanding payments on causal prefixes of 0.

| Opening | Decisive group | First decisive entry, ordinary / reversed | Offset | Choices left after group 512 |
|---|---:|---:|---:|---:|
| Level 2, 1477 | 426 | 1,182 / 1,181 | 106,821 | 2 × 2 |
| Bounded 202, 1477 | 391 | 1,083 / 1,084 | 212,896 | 18 × 11 |
| Bounded 202, 1478 | 476 | 1,321 / untested in this fit | 101,376 | 1 × 9 |

## What was withheld

For seed 1478 we generated only the prefix through the first issue after mark 512. Before the complete releases we froze the [forecast](forecast.json), SHA-256 `c1190e56618492591b80a19131e04f777c53987fd0721023f9c70eb8e115375a`. We supplied the wiring, service rule, 80,000 extra at 7 and the menu of offers. Funding enters at each named station’s own intake containing receipt 520.

| Offer | Funding on bounded 202 | Entries through service after mark 23,726 | First distinction |
|---|---|---:|---|
| A | Two at 19, one at 38 | 65,978 | Against B at 2,323 |
| B | One each at 3, 8, 50 | 65,980 | Against C at 2,323 |
| C | Two at 19, one at 23 | 65,978 | Against A at 13,611 |

No grant affects the first 640 marks. Start at three receipts per intake. Before the first grant each neighbour with at most $n$ receipts sends at most $\lceil n/3\rceil$ to any one door. Iterating these bounds with 640 payments from 7 gives at most 404 at any target. Through the forecast 7 can pay every door since $3\times23726<80000$.

The [predictor](predict.py) takes every surviving opening forward and verifies every required grant fires. It reports when the possible prefixes become disjoint. All three sets on 1478 are singletons. The hashes cover the predicted prefix including the first 1,422 entries. On bounded 202 at 1477, C admits two continuations per priority. A and C are guaranteed distinct by entry 13,665 or 13,666 and actually differ at 13,625 or 13,626.

## The work reading

For prices we additionally disclose 7’s first door. After clearance add funds at 0 only, allowing all returns. Each job starts on a separate copy. The price is the least fresh funding that achieves the stated number of gross issues from 0.

| Opening | Offer | 16 issues | 64 | 256 | 1,026 |
|---|---|---:|---:|---:|---:|
| Level 2, 1477 | A or C | 9 | 40 | 156 | 624 |
| | B | 10 | 40 | 155 | 624 |
| Bounded 202, 1477 | A or C | 10 | 40 | 157 | 625 |
| | B | 9 | 40 | 157 | 624 |
| Bounded 202, 1478 | A or C | 9 | 39 | 155 | 623 |
| | B | 10 | 39 | 156 | 624 |

On 1478 the same 623 units bought 1,026 issues under A and 1,025 under B. The [replay](check.py) checks each price and one unit less on 120 purchases, counting each traversal pair once. Interpreting payment costs as physical energy needs independent calibration.

**Why the calculation works.** Once every grant occurs we may move the funding to the beginning for the final counts. Fix a clearing history with that total funding. If another legal history first exceeded a worker’s final count, every other worker would so far have sent at most its clearing prefix along each door. Even with all grants available, the worker would lack the surplus for that extra issue. Applying this both ways gives equality. Increasing funding can only increase or preserve the counts by the same argument. Ordered forecasts use the actual intake rule.

Run `python3 -IB check.py` to verify the forecast, [paired signs](ODDS.md) and books. Run `python3 -IB challenge.py` and `python3 -IB acquire.py` to regenerate both sets of releases. The [subsequent local questions](README.md) use the same A and C.
