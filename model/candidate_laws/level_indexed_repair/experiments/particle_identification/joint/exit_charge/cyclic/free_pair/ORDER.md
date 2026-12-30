# Which memory carries the order of two commands?

**Ada and Bea can each identify three orders in their own original Level 1 books. A later probe sees the same answer in all three cases.** On certain other preparations even the original books of every worker miss a swap. There is a simple way to make the order readable. [Three grants at a time](THREE.md) guarantee it for two adjacent donors.

This is level-indexed repair v0.1. The final law remains open. The [fixed-grant bound](FIXED.md) separates recovery from original journals from the stronger demand that a fresh probe can read the entire response indefinitely.

[First plan](ORDER_PLAN.md) · [Native runs](order_acquire.py) · [Records](order.json.gz) · [Swap plan](SWAP_PLAN.md) · [Swap runs](swap_acquire.py) · [Swap records](swap.json.gz) · [Scalar replay](order_read.py)

## 2a · A clock report during the commands and another after them

On each complete standard sphere take A to be a grant at Ada and B a grant at Bea. Settle the opening and every grant. Start the comparison after 120 repetitions of AB. Measure the first four local entries during each command word. R records an incoming payment and I a local issue. Each line uses one run for the two readers.

| Level | Programme | Ada at 0 | Bea at 11 on Level 0 or 7 on Level 1 |
| ---: | --- | --- | --- |
| 0 | ABB | IRIR | IRIR |
| 0 | BAB | RIIR | IRIR |
| 0 | BBA | RIIR | IRII |
| 1 | ABB | IRIR | RIRI |
| 1 | BAB | RIIR | IRIR |
| 1 | BBA | RIRI | IRII |

On Level 0 they can distinguish the three by comparing records. On Level 1 each can do it alone. These four-entry summaries were chosen after acquisition. Both receipt priorities give the same table. The choice of command admits work at the station doing the reading. These are witnesses of the drive, with no inference of a separate internal spin.

Repeat AB 120 more times. Then fund both readers together, three times, clearing after each pair. The common block returns every answer of each of the two proposed rotation tables to itself. For the actual grants even the whole common block gives identical new compact books and identical trains of reported peer marks across the three programmes at fixed level and priority. The most recent reader marks at every worker exceed both corresponding pre-block dates after five grants on Level 0 and three on Level 1.

| Level | Readers' credits before final probe | Credits after probe | Probe issues | Distinct fresh reports across the three programmes |
| ---: | --- | --- | ---: | ---: |
| 0 | 869, 854 | 880, 865 | 232 | 1 |
| 1 | 1759, 1774 | 1771, 1785 | 965 | 1 |

The counts include issues to collectors. Every new compact entry, both clock reports, all retained pages and all direct offers and acknowledgements agree. A reader given only this final probe has success probability at most one third on equally weighted orders. Copies of the command history change that conclusion.

## 2b · A swap that no local journal sees

After the first 120 AB repetitions add AABB on Level 0 or one A followed by 35 Bs on Level 1. Compare AB with BA from that common preparation. Append one A, then the same three paired probe purchases.

| Level | Issues on the A path | Issues on the B path | Shared working registers | Cost of the appended A |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 20 | 12 | 0 | 41 |
| 1 | 20 | 37 | 0 | 597 |

**Every local book is identical, including the positions of grants in that book.** At Level 0 the service resumes in opposite lanes after the swap. One common A removes that difference. At Level 1 the lanes already agree. The two complete histories on each level then agree in all the compared records through the final probe. The laboratory's list of commands would distinguish the runs. It is unavailable to the readers.

Omit the extra preparation selected by tracing the paths. Now the two paths traced separately share 9 or 73 workers respectively. The actual AB and BA books differ at 0 on Level 0 and at 0, 2 and 7 on Level 1. Both controls hold under both priorities.

## 1 · Why the path test works

Start with one resident per worker and one extra at a time. A grant travels until a collector takes it. Trace each of two grants separately from the same opening. Disjoint paths through working registers leave each other's next doors, labels, pages and reported dates untouched. Exchanging the grants changes no local entry. The closed service lane can still differ. The next single grant starts a unique path in either case since waiting for its lane makes no entry.

Conversely, if the two traces meet, choose a common worker minimizing the sum of its first visit indices. Before that visit on each separate path no arriving edge can be the same on both, since its payer would be an earlier common worker. In each ordering the first path follows its separate trace. The chosen worker's first new entry therefore differs by payer, or is an issue instead of a receipt when one path starts there. The diagnosis uses the worker's book including its payer slots. A detector discarding those slots can miss the difference.

## Reproduction

Run `python -IBS order_read.py` here. It replays the standard openings, checks each grant, matches all words and clock reports and compares the two [measured tables](TIMING.md). Use `python -IB order_acquire.py` and `python -IB swap_acquire.py` with NumPy and a C11 compiler for the native experiments. The SHA-256 digests of the two archives are `396f74559a4c81e4c9503ca1ba495127a92153b7a95dd61fb8ff5bdb412625b6` and `8faae7c37728e42e812a49b3f01cb7fef7d58ba583d98cd4883639eadd2d9679`. All contrasts are deterministic on the specified openings.
