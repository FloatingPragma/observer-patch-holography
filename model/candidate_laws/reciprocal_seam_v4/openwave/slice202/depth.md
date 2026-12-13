# How much history can each receiver use?

**Count one tick for each productive local commit.** Observer 0 writes its own home at tick zero. Tick 7,905 adds 23,110 reports in one commit. Tick 13,952 adds 40,641. The next comparison may involve a home beyond the certified core. This is an open prefix. On a fully settled sphere an observer also writes a final seal after the last productive comparison.

[Interactive histories](https://floatingpragma.ai/experiments/lss202-data.html?law=v4#notebook) · [Counts and thresholds](depth.json) · [Reader](depth.py) · [Seven-way test](ranges.md) · [Shared specification](../../../reciprocal_seam/SPEC.md#renewal-of-an-observer-record)

## Exact depth and a guarantee for other receivers

Fix the mutually enrolled graph and the initial reports. By the [receipt shell theorem](../../../../../Lean/Geometry/ObserverReceiptShells.lean), a receiver gets a home's report for the first time at the number of hops in a shortest enrolled path. Every intervening shell on a shortest path is nonempty. Take H = 13,952, one less than the first reachable halo at observer 0. For a home x first heard at d, the triangle inequality puts its distance from every reachable halo at least H + 1 − d. Thus every supplier chain of length at most H − d stays inside the certified core. A path from x to that halo exists via observer 0, so x has a new report for each of those positive counts.

Accordingly the number W(t) of distinct homes observer 0 has heard through H − t is a lower bound on how many receivers have at least t productive local ticks. The same information also certifies that, through these local budgets, the centres of those comparisons need no unobserved exterior report.

| Local ticks per receiver | Last tick counted at observer 0 | Guaranteed receivers |
|---:|---:|---:|
| 2,582 | 11,370 | 188,658,281 |
| 4,653 | 9,299 | 126,175,897 |
| 6,976 | 6,976 | 70,995,349 |
| 7,904 | 6,048 | 53,357,085 |
| 10,000 | 3,952 | 22,768,107 |
| 12,000 | 1,952 | 5,547,385 |
| 13,952 | 0 | 1 |

If the objective is the largest guaranteed product of receiver count and **one common minimum record count**, t W(t) peaks at 4,653 for this journal. If depth at observer 0 is the objective, use the whole prefix. Summing W(t) over positive t gives at least 1,320,827,135,385 local productive commits implied by the recurrence. This calculation stores seven journals. It does not run a trillion independent measurements.

## Direct check on seven histories

| Receiver offset | Last certified tick | Distinct origins including home |
|---:|---:|---:|
| 1597151118 · observer 0 | 13,952 | 284,099,809 |
| 1597151106 | 13,951 | 284,072,118 |
| 1597151119 | 13,951 | 284,049,564 |
| 1597151113 | 13,951 | 284,073,174 |
| 1565594273 | 10,238 | 152,777,979 |
| 1565594284 | 10,237 | 152,777,979 |
| 1565594275 | 10,239 | 152,777,979 |

The [independent traversal](peers.cpp) visits enrolled suppliers in receiver slot order. Equal-length paths prefer the first slot. An early implementation traversed unilateral offers, failed reciprocal timing and was discarded. The corrected traversal uses the mutual service receipts. Its [packer](peers.py) checks reciprocal times, and its central compressed journal as well as the decoded records agree byte for byte with the [registered reader](receipts/level202-r13952/level202-central.json). The histogram audit recomputes all tick, port and load bins from each packed journal. Use the [history index](receipts/journals/histories.json) and [49 comparisons](receipts/journals/exchanges.json) to repeat it.

These are personal counts in this particular home-report protocol. They date when each receiver learned a reading. They do not date a later strict repair, an independently prepared v4 exchange or the emergence of a particle. Matching numerical counts on two instruments supplies neither a clock synchronization nor a conversion to seconds.
