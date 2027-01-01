# What can one purchase distinguish?

**2a and 2b · [The continuing experiment](README.md) · [Single and overlapping returns](https://ldc.floatingpragma.ai/?view=openwave&experiment=leaf-overlap).** The same pair of preparations gives identical answers to every isolated payment. With overlapping payments 0 can distinguish them using just the sign of one entry. With a larger budget the signs can again coincide, yet a mark from observer 5 separates the pair.

## Two preparations indistinguishable under serial service

Use the cleared [A, B and C programs](../../FORECAST.md#what-was-withheld) on bounded Level 202 seed 1478. Omit the extra grants at 0. Give a unit each to 27 and 71 or both to 71, then clear. Both choices preserve 0’s entire earlier record. All new entries are confined to 46 and these two leaves. The [reader](check.py) checks the funding and entries on the [native books](records.json.gz).

Now grant one unit at 0 and wait for clearance before each repetition. When one payment enters 46 from 31, it either exits through a leaf or returns to 31. The next-door indices at (46,27,71) begin at (1,1,0) or (1,0,1) in the chart. Advancing one isolated payment at a time gives the same repeating return bits **1010100** for both. The pair of indices returns to its start. No other station can see how many transfers were needed inside that subtree from the signed words outside it. This proves identity of all isolated replies at 0, including the reports from 5. An extra elapsed-time signal would be a different detector.

Even for larger batches the **channel totals at 0 after clearance** agree at every fixed total admitted at 0. Compare each history with isolated grants of that total. If either history first exceeds the other's final number of issues at some station, the prefixes everywhere else have supplied at most the other history's incoming totals. With the same grants that station cannot have enough left to issue again. Thus the final numbers of issues and the corresponding door counts agree for each opening.

## One batch with no intermediate grant

Compare every size from 1 through 404. Here an entry is any payment recorded at 0. A receipt is specifically incoming. The [native sweep](acquire.py) uses both intake priorities and both traversals, 9,696 releases.

| Program | Only size changing 0's signed word | Entry at 0 | Every larger tested size gives a different clock mark |
|---|---:|---:|---|
| B | 72 | 164 | Receipt 47 reports 17,316 versus 17,315 |
| A or C | 234 | 536 | Receipt 152 reports 17,421 versus 17,420 |

On the named entry the first preparation gives a receipt and the second an issue. The other sizes preserve every signed entry. The smaller ones also preserve the marks and final direct registers. With some priorities a mark carried forward to the named receipt first reached 0 one receipt earlier.

## How much can 0 learn from this tree?

Take one resident per worker, no mobile surplus, blank labels, the recorded 22-station wiring, known priority and rooted last issues. Each worker has issued at least once. Its last arrow points out or to a worker that necessarily issued later before clearance, so the arrows cannot form a cycle. On this tree only pairs pointing at each other could form a cycle. Count all openings satisfying this rule. The count is an upper domain for the earlier preparations. No distribution or claim that a particular seed reaches every opening is needed.

**Serial.** The [exact calculation](serial.py) classifies a branch by its next return bit and the class after that input. Refining until stable gives all possible infinite reply strings. To count complete openings first choose 0's previous door. Only the corresponding branch must exclude a last arrow back to 0. Combine the three independent choices by multiplication and add over the three doors.

| Branch | Rooted choices | Allowed if 0 points there | Serial classes | Restricted serial classes | Inputs to distinguish all serial classes |
|---|---:|---:|---:|---:|---:|
| 3 | 17,271 | 9,522 | 17,271 | 9,522 | 274 |
| 5 | 16,335 | 9,903 | 10,890 | 6,602 | 174 |
| 7 | 3 | 2 | 3 | 2 | 2 |

There are **1,543,973,319** rooted choices and **1,029,315,546** serial classes. Exactly 501 isolated units suffice in the worst case. To see how the bound is computed, take the first differing bit of any branch. Before that issue, count the largest possible number of exits in the common prefix of that branch. Add the largest number of exits in each other branch for the visits forced by cyclic order. Each exit ends one purchase. One more purchase reaches the distinguishing bit. Maximizing gives 501. Two checked rooted choices agree through 500 purchases and 1,140 entries. On the next, one gives a single issue and the other five entries. This is a worst case on the rooted domain.

**One large batch.** Give 0 at least $3(1924+1)$ units so it can always pay the first 1,925 triples. All other workers get at most three per intake and spend them on the next service. The [decoder](decode.py) therefore advances each branch separately with one incoming per group. At 0 it reads whether each station paid between consecutive triples. It also takes the parity of 5's reported credit minus its first report on direct returns during the first 375 groups. That report is current on a direct payment. No other path through this tree can bring 0 a later credit of 5 first.

Enumerating the legal initial doors in each branch gives distinct answer strings for **every** choice after 1,924 groups for 3, 375 for 5 and two for 7. One fewer group in each branch leaves a tie with that reader. The first issue identifies 0's own door. Thus the same paid experiment identifies every rooted choice. The branch computations are exhaustive. We counted the whole tree by multiplying the branch counts.

**Consequence for a proposed quantum description.** On this fixed apparatus a mixture of rooted choices can be read back from the joint answer distribution. Every subsequent signed payment experiment depending only on those choices, with specified external controls, has a classical description by conditioning on that answer. This also covers any subset of reachable choices. It does not recover arbitrary old records or identify an unknown source of new grants. The phase change in the [continuing experiment](README.md) is observable, yet does not require noncommuting quantum effects.

## Replay

From this directory run `python3 -IBS serial.py` and `python3 -IBS periods.py` for the finite counts and clock comparisons. With NumPy run `python3 -IB check.py` and `python3 -IB decode.py`. The native acquisitions use the project compiler and NumPy. Run `python3 -IB acquire.py`, `python3 -IB held.py`, `python3 -IB phases.py` and `python3 -IB restore.py` to check both traversals. In the fresh experiment we wrote the [short prefix](prefix.json.gz) and [forecast](forecast.json) before continuing. Its SHA-256 is `7e99ad608bd609a3d609af88cbe800a5b3b25cfc4835b753ff91765910cbbeaf`.
