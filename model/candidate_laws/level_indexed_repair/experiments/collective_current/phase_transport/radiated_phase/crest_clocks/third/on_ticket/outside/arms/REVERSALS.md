# Which trips can keep their duration when the order changes?

On the complete Level 0 sphere, **a stable table of directed durations for these first deliveries has exactly 74 free entries out of 108**. The others follow from the first 74. Reversing the orders forces some distinct receipts to tie in any such description. The books do not establish the stability assumption.

Level-indexed repair v0.1. The final law remains open. [Plan](SPAN.md) · [Native runs](span_runs.py) · [Checker](span.py) · [First example and sign test](PRIORITY.md)

## 2a · Which messages reached the observers?

For every simple eight-contact circuit use four independent source bits, one per even register on the circuit. Each mounting uses seed 31000 and four units per working station. The other stations start without a label. On each ring alternate minus and plus. Use the opposed and reversed orders of the first example. Every relay learns its two neighbours' bits. Its first reply tells each source the bit of the source on the other side. All sixteen selected legs in the fully labelled opening give first deliveries.

There are 36 circuits. Each gets two orders and sixteen label choices. All 1152 openings settle under the native service in both enumeration orders and agree with the scalar implementation. The reader checks 9216 single-switch comparisons. For the first 17 independent rings it checks 17408 entries at the two ends of the selected legs against the local rule. The other 19 give 19456 more. The split uses contacts alone. These counts include controls and repeated entries. The entry formula was checked after acquisition.

## 2b · What a stable clock interpretation would require

Suppose one positive duration table from issue to receipt applies to all these selected **directed** contacts. Allow an overall positive rescaling on each opening. Dates must respect book order, allowing ties. No clock starts have to coincide. This tests the proposal that travel readings survive changes of labels, orders and placement of the apparatus. It does not impose a physical duration on every payment.

Take only the eight launches on a circuit. Each source contributes minus the difference of its two issue dates, plus-contact date less minus-contact date. Each relay contributes the corresponding difference of its two receipt dates. The sum is the alternating sum of the eight directed durations. On the opposed mounting all eight contributions are nonpositive. On the reversed mounting all eight are nonnegative. One common table forces a zero sum in each case. Each individual contribution must then vanish. Repeat for the eight replies. There is no assumption about the delay between receiving the two questions and sending the answers.

Thus a positive time increment for **every** receipt conflicts with exact stability. For a finite tolerance, express both runs in the proposed common units. If each directed duration changes by at most d, the change in its eight-term sum is at most 8d. The absolute local gaps across both orders add to at most 8d because the signs reverse. Four receiving stations per order with gaps of at least t would require d ≥ t.

### Why the dimension is exact

Each direction from one side of the bipartition to the other has 54 unknowns. Modulo two the checker finds 17 independent circuit rows in the prescribed order. An odd determinant stays nonzero over the reals. The two directions have disjoint columns. In either direction the following assignments solve every equation.

    duration from i to j = s_i + r_j.

A connected graph lets one freely choose the value at the first vertex and recover the other endpoint terms from 37 spanning-tree edges. Only one common shift of sender terms against receiver terms leaves all edges unchanged. Thus 37 independent changes per direction already satisfy all the tests. The rank bound leaves exactly those changes. The remaining 19 equations per direction follow. The reader also checks a constant table, nonuniform endpoint terms and each of 108 isolated shifts. Each isolated shift violates an equation in the first 17 circuits.

### Can later receipts remove the freedom?

For any such table of positive sums choose a separation L larger than every r_i + s_i and positive. As a consistency witness index the half-services by n. Assign each issue by i in that service the date nL − s_i, each receipt at j the date nL + r_j. Trips have exactly the selected durations and the next issue after an intake is later than that intake. Entries within one operation may tie. This extends to all working payments throughout the books without changing their order or labels. The index is used to exhibit alternatives. An observer never obtains elapsed time from it.

Combining [two simultaneous circuits at observer 0](THREE.md) tests what the date ambiguity would mean for a single receiving clock on a different preparation.

## Replay

Run `python -IBS span.py`. With native dependencies run `python -IB span_runs.py`. The [prefixes and full-book digests](span.json.xz) have SHA-256 `c16dd1c8d07071e36733142e7153c8298a3f265465c67267124ba74b0ae7d5a3` as stored. The contact chart comes from the [checked ordinary openings](CIRCUITS.md).
