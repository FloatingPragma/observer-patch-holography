# What 8 has to tell 19

**2a and 2b · Level 202, opening 1486 · PC-005056 and OW-03 calibration.** Predict the next gap at observer 19, once for each of the first 100 receipts from 8. One outgoing triple before the next receipt gives bit 1, two give 0. Across the [704 preparations](BOOK.md) there are fourteen bit strings. How much internal memory does a single predictor need for certainty?

| Input at each request | Initial information allowed | Minimum number of classical states or quantum dimensions |
|---|---|---:|
| [Identical request](DEVICE.md) | Any setting information | 458 |
| 8’s delivered receipt count | Any setting information | 6 |
| 8’s delivered receipt count | Common start | Impossible |
| A flag for a new grant to 8 | Common start | 3 |
| Flag and count | Common start | 2 |

The second and third rows use a [native replay](direct.py) with observers 8 and 19 designated to carry clocks. The last two are comparisons with an additional message inferred from 8’s grant list. They require a channel to 19. No clock rate, angle or source strength is supplied by this comparison.

Keep the update fixed. Charge all persistent information to the predictor, including any counter or readable output history. Give it the current message only. Include no extra timing of requests. The external source and its memory are outside this cost. The table concerns finite predictions on this menu. The number of predictions checked counts repeated settings, with no weighting as independent trials.

## The native reading

Observer 8 numbers its incoming receipts. Call the number reached at the kth payment to 19 $m_k$. Each of the 102 native reports at 19 equals the count reconstructed from 8’s signed book. The two traversal orders reproduce the same reports, all eight signed books and the logged grants. [The first incoming distinction](ARRIVAL.md) explains why changing the source from 40 matters even before 19’s own entries change.

The first short gap is $i=20+2s$ for preparation shift $s$. Its six possible positions are $20,24,26,34,38,42$. Up through and including this request, all settings give prefixes of the same input stream

$$
 m_k=3k+\mathbf1_{\{k\ \mathrm{even}\}} .
$$

Feed that single stream through request 42. The position of the first 1 is a measurement on the initial memory. At each of the six starts it must return the corresponding position with certainty, since no input differs until after that decision. Therefore those initial memories must have disjoint supports. More generally, let $p_i$ be the success probability of the full sequence for one selected setting per position. The six distinct first-position effects sum to at most the identity. Each probability is bounded by the trace of its effect, so $\sum_i p_i\le d$ in dimension $d$. A common start instead gives $\sum_i p_i\le1$ independently of dimension.

**Six suffice.** Start in state $q=i$. At each input $m$ answer 1 just when $m-3q$ is 1, 4, 57 or an entry in this table.

| Current q | Other offsets |
|---|---|
| 20, 34 | 68, 74, 79, 80, 91, 103 |
| 24, 38 | 86, 92, 115, 127 |
| 26, 42 | 68, 85, 103, 105 |

Keep the state except for four changes after answering.

| Current state and mark | New state |
|---|---:|
| 20, 139 | 26 |
| 26, 140 | 20 |
| 34, 181 | 42 |
| 42, 182 | 34 |

These changes resolve the two collisions of an immutable shift with a current mark. In state 20, mark 140 can mean the short gap 47 or the long gap 48. Only the latter follows 139 on those trials. The other collision is at 182 for start 34. The [finite check](driven.py) evaluates this update against every bit in the signed books. It uses no spacing label or request index.

## A new message that removes the need for a prepared start

Let 8 flag a grant since its preceding payment to 19, counting grants through the instant just before the new issue. Start with no previous payment. Observer 8 can report this on the payment itself. **The four flagged payments predict four short gaps. The gap immediately after the first flagged one is also short. These are all five.** This is exact on every setting in the menu, including the staggered control of [ARRIVAL](ARRIVAL.md). The grants are laboratory interventions.

A three-state predictor starts waiting for the first flag, copies that flag, forces the next answer to 1 and then copies all subsequent flags. For necessity use the zero-shift trials and compare the memories about to process requests 19, 21 and 38. Each gets a 0. Only 21 must answer 1. For 19 and 38 the common input 010 requires 011 and 010 respectively. Pairwise perfect discrimination forces three orthogonal supports even with quantum memory.

When the count is also reported, retain just one bit. Start it at zero. Answer with the OR of that bit and the flag. Replace the bit by 1 exactly for a flag accompanied by a count in 61, 73, 79, 103, 115 or 127. A memoryless answer fails at counts 118 and 130, each with flag zero, where the records require both outputs.

**Why the grant matters.** For one ordinary-priority, route-zero, command-zero example per shift, compare all fifteen pairs at the earlier first short gap i. Follow signed payments backwards as in [ARRIVAL](ARRIVAL.md). Even after 19 makes the common outgoing triple, the eight signed prefixes in its past agree. The next entry at 19 differs. Observer 8 has already issued the matching payment at entry 6i + 1. In the early arm it received a grant after entry 6i. In the late arm it had received none. A record of funding can carry information missing even from the complete signed past. This result concerns these prefixes and the chosen grants. It does not assume that all of 8’s records are delivered to 19.

## Recheck

Run `python3 -IBS driven.py` and `python3 -IBS arrival.py` here for the archived evidence, including [8’s delivered marks](direct.json.gz). Run `python3 -IB direct.py` with the native dependencies to remeasure all 704 settings in both traversals. The tests compare decoded data. The archive stores the panel name, six original setting fields and 102 reports per setting. The device comparisons supply no free oscillator, Born probabilities or transformation from receipts to proper duration.
