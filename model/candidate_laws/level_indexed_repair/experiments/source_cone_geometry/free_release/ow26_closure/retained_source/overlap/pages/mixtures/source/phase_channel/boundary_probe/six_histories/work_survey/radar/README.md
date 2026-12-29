# How long does a signal take to come back?

W and its three neighbours obtained two-way signals on every one of their six pairs, in both directions. On the narrow collar, W once received a return from the farther neighbour at receipt 23 and a return from the nearer neighbour at receipt 25. “Farther” here means the independently measured [work distance](../README.md). Both readings date back to the **same W issue**, at receipt 22.

### Launch, turn and return

After Z records date 11 or 12, fund one query at a time on separate copies for each emitter. Name W’s doors A (…364100), B (…364126) and C (…364114). Enrol Z as a fifth reference. Each emitter makes 24 consecutive one-grant launches. For a passive return, the named target must accept the paid query and the same continuous chain must subsequently reach the sender. A single chain may pass several targets. Its later returns can therefore date several target encounters. Every transfer in a qualifying chain has a matching issue and receipt in the two observers' books. Each sender reads its own number of intervening receipts.

At each genuine contact, independently fork the settled query and pay the target to send one extra unit. A matched control fires the target on the pre-query copy. Paying the target is a supplied reply mechanism. The [registered protocol](PLAN.md) keeps these customer-funded answers separate from spontaneous onward transmission.

| Collar and delivered date | Contact / passive return on first launch, out of 12 | Contacts over 288 comparisons | Passive returns | Paid answers | Target reaches sender on matched query-off control |
|---|---:|---:|---:|---:|---:|
| 3, 11 | 7 / 2 | 154 | 79 | 84 | 83 |
| 3, 12 | 3 / 0 | 158 | 80 | 82 | 86 |
| 5, 11 | 5 / 0 | 154 | 81 | 93 | 87 |
| 5, 12 | 3 / 0 | 165 | 88 | 92 | 91 |

The first column uses the original post-report preparation at every sender. Later launches include that sender’s previous queries in their history. Each 288 is four emitters times 24 launches times three possible targets. The paid/control counts use the actual contact opportunities in the third column. Withholding the original query changes whether the subsequent paid unit returns on 103, 98, 92 and 93 of those opportunities, respectively. Every directed pair involving Z also has a passive return during the 24 releases on both dates and collars. Histories yielding the same date give the same readings in these surveys.

### Does this clock reproduce the work ruler?

On narrow date 12, W’s 14th query enters B on B[23] and W records its first post-B return at W[23]. The chain goes out again, reaches A on A[30] and returns at W[25]. The squared W–B and W–A work lengths are $190/288$ and $187/288$. Thus the shorter work edge was encountered and answered later in this circuit. The two targets were encountered by one routed signal. There were 4, 13, 5 and 10 strict reversals across all shared-launch target comparisons in the four rows, respectively.

The minimum observed passive duration over 24 launches also fails an exact within-sender proportionality test. On wide date 11, A’s minimum durations to W and B are 1 and 4 receipts. The ratio of their work lengths is $\sqrt{281/190}$. Even if A's ticks were uniform with period $P$ and its emission had an unknown phase, the shortest observed A–W round trip would take at most $P$ and every observed A–B round trip at least $3P$. Three of the four raw minimum matrices also fail reciprocity with any fixed positive unit for each sender. A symmetric range would require equal clockwise and counterclockwise products of the three durations around each triangle. On wide date 12 every minimum is one receipt despite different work lengths. During the extension to 192 launches, all twenty directions including Z reached the exact one-receipt floor by launch 39. [Held continuation and endpoint calibration](extension/README.md)

A simpler timer starts at the last departure from the sender before a target encounter and stops on the first return. With one funded chain, every such elementary excursion advances the sender exactly one receipt. Its reading cannot distinguish path lengths. The [crossed-pilot experiment](crossed/README.md) gives W independently sourced clock marks strictly inside the full exchange. Locating those marks on an individual transfer remains open. These results give finite communication latencies on a paid routing apparatus. Converting them to proper range, area or a gravity measurement requires a propagation and turnaround calibration.

Run `python3 -ISB read.py` to audit the [paired books](books.json.gz) and see the full directional table, including missing returns. Run `python3 -IB acquire.py` in the simulator environment to reproduce every launch and both reply controls.
