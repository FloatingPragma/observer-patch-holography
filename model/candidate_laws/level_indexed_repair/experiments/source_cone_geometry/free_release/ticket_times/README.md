# What can one observer's clock tell us about a single transfer?

Suppose observer 0 knows the exact dates of all its receipts. Can the stations tell whether each payment adjoining 0 took three times as long as one farther away? On the ordinary signed journals, both that account and its reverse satisfy every recorded order. Equal flight durations fit as well. A second experiment changes which payer a receiver hears first. On that circuit the observers can rule out equal flight times using their records alone.

### The timing test

Join an issue to its matching receipt using the two stations, the transfer's ordinal and its payload. A drain issue stands alone. Try placing each joined pair in one block, respecting the order of entries in every local journal. The [reader](read.py) does this from the signed books. At each step the issue and the matching receipt must both be next in their respective books.

| Opening | Matched payments per priority | Receipts at observer 0 | Largest gap in block ranks between its receipts, ordinary / reversed |
|---|---:|---:|---:|
| Complete Level 0 | 3,070 | 98 | 102 / 92 |
| Complete Level 1 | 77,018 | 578 | 401 / 448 |
| Bounded Level 202 opening | 6,623,952 | 1,913 | 16,970 / 29,816 |

The construction also explains why these ordinary priorities pass. Within each half-service one lane sends and the other receives. List the senders in the common priority used by the listeners and retain each sender's door order. Concatenating those lists respects every station's journal. This is one possible ordering of events for the proof. It assigns no ticks to unobserved repairs. [Reference service](../../../../SPEC.md) · [Receiving priorities](../../../../opening.py)

Give each block an end date. At successive receipts of observer 0 use the dates that observer supplies. Interpolate strictly between them. The finite list has a positive minimum spacing. Any proposed list of positive flight durations now fits after one common reduction in scale. Put the issue that far before its own receipt, keeping it after the preceding block. All local inequalities and the exact dates at 0 survive. The replay uses unit receipt intervals at 0 and checks three duration profiles. The proof works for arbitrary strictly increasing dates at that one observer. It establishes a chronological extension of the records. Distances, simultaneity and proper durations need independent readings. [Formal timing lemmas](LocalTickets.lean)

### Can this test ever rule out equal flight times?

Yes. Fund three alternating senders on a six-station Level 1 circuit. Sender $i$ issues $A_i$ before $B_i$. With the changed receiving priorities each listener receives $B_i$ before $A_{i+1}$, with indices taken modulo three. Summing the three strictly positive issue gaps and the three positive receipt gaps gives exactly the total flight time of the three $A$ payments minus that of the three $B$ payments. The former must be larger. Each local comparison survives a change of clock units that preserves the local order. The ordinary priorities on the same stock and hands admit equal durations. The changed listening order is an experimental control.

### A bound from one observer on a longer flight

On wide-collar date (1,2), observer W counted at most 44 paid transfers between two consecutive returns to W within one launch in the first 24 launches. The maximum occurred on launch 20, between W's receipts 36 and 37. Among the next 168 launches, W counted 196 on launch 188, between receipts 299 and 300. If each of those W intervals has the same duration $T$, every transfer takes at least $\tau$, and the consecutive issues follow their preceding receipts strictly, the held reading requires $\tau<T/196$. The earlier maximum alone gave $\tau<T/44$. W has counted the crossings directly. Comparing the two interval durations needs its own calibration. [Held return records](excursions.py) · [Work distances measured during four held flights](in_flight/README.md)

Replay the [archived journals](books.json.gz) with `python3 -ISB read.py` and the return comparison with `python3 -ISB excursions.py`. For native reacquisition run `python3 -IB acquire.py` in the simulator environment. [Test plan](PLAN.md)
