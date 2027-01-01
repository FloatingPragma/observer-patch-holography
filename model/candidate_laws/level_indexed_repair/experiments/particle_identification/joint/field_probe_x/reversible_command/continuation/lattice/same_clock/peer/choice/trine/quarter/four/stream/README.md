# One source passes two successive questions and fails at three

**2a and 2b · A comparison across trials.** Observer 32670820 takes the first receipt on the straight V outlet of group B in the [four-pair experiment](../README.md). Compare two balanced preparations. On one, Z and its opposite occur equally often. On the other, L and its opposite do. One mark gives identical frequencies. Even **two adjacent marks** give identical frequencies under every allowed detector comparison. Looking across a gap of two marks distinguishes them using just this one outlet.

| At 32670820, out of 524,288 | Balanced Z | Balanced L |
|---|---:|---:|
| Mask 7 on the first receipt | 262,144 | 262,144 |
| Same answer on the next trial | 262,144 | 262,144 |
| Same answer two trials later | 262,144 | **327,376** |

This extends the observation period of the [calibration test](../PANELS.md). It matters which histories the observers can compare. A model equating the two preparations on single trials and then drawing independently predicts 262,144 in the last cell. A comparison of the first and third trials exposes the dependence.

[Plan](PLAN.md) · [Source books](books.json.gz) · [Outlet books](outlet.json.gz) · [Reader](read.py)

[A test with larger notebooks](forecast/README.md) uses a fixed signed preparation. Nine earlier public signs predict all twelve possible first readings. On positive L a repeated U product gives zero double positives two marks apart, against 32,768 if the balanced calibration transfers.

[Two questions at 0](local/README.md) use the source directly. Moving one grant leaves a complete twenty-entry reply fixed and changes a second reply at identical cost. [One extra bit](local/ODDS.md) changes what 0 can predict with the adaptive sign protocol.

## What runs freely and what the laboratory does

One deposit drives an induced tree on Level 2 and a second placement on bounded Level 202. Each worker has one resident. Observer 7 alone starts with 1,340,000 extra units. The remaining exits go to a collector. Use seed 1477, blank labels, both receiving priorities and both service traversals. Observer 0 counts **receipts from 7**. The readers pool signed records afterwards. No intervention or filtering selects the next payment.

The laboratory converts each such mark into nine bits and uses them to choose orders on a fresh copy of the detector. It supplies this conversion, the contacts, the earlier split rules and the detector operations. The two trees and the bounded 202 detector are separate runs. There is no physical wire between them. The phase of the counter below is a reading of a repeating clock. It has no assumed relation to a quantum phase.

* [Source acquisition](acquire.py) stores the complete local payment books. Use marks 513 through 524803. All needed issues are present by mark 427. Count the first 524,288 starting marks with actual successors. No wrapping or sorting is needed.
* [Detector acquisition](outlet.py) uses 1,024 mounted releases on the width-five placement, one for each nine-bit word on each balanced preparation. All four groups pay. B chooses straight V, the others U. The reader checks every local entry, then looks up 32670820's first mask for each source word in delivery order. The three rows above are counts on that composition. They reuse measured responses.
* The [decoder](detector.py) uses bits 0,1,2 for the three extra orders, bits 3,4 for the first two orientations and bits 5,6,7 for the earlier sharp split rule. Bit 8 chooses the opposite sign for balanced trials. For a fixed sharp sign it is unused. Fixed T uses bits 5 through 8 for the **supplied** sixteen-way selection. All twelve fixed preparations reproduce the old instruction weights. The earlier signed responses give the same Z signs before and after the gate change and M positives on 512 of 512 turned L inputs against 640 of 1,024 in the L/R mixture.

## The counter from local books

The [last-door comparison](../../../../../../../../../../../../../../openRSI/community/sphere/TEN.md) can be used with unfinished traffic. Choose the tree to admit integer weights $h$ satisfying $3h_i-\sum_{j\sim i}h_j=43\cdot 2^{19}[i=0]$ on the 21 passive workers. Set the feeder and collector weights to zero. The reader verifies this equation against the measured contacts. Here $h_0=10448955$.

At each mark take observer 0's prefix through the specified receipt. For a receipt from any passive worker include its payer's prefix through the matching directed issue, recursively. Stop at the feeder boundary. This identifies causal predecessors among the participating books. No one has to decide whether two unrelated issues were simultaneous.

1. With payees $a,b,c$ in cyclic order, report $h_i-h_a$, $h_c-h_i$ or 0 according as the last issue used door 0, 1 or 2.
2. Add $h_i$ times the number of recorded receipts less issues at each worker. For each internal issue included without its receipt, add the recipient's weight.
3. Sum modulo $2^{19}$. A new issue to $j$ changes the door report by $h_i-h_j$, removes $h_i$ from the local balance and contributes $h_j$ to the sum over outstanding receipts. Each internal receipt moves the same weight from outstanding to local. Only a receipt from 7 changes the total, by $h_0$.

The first total is 100224 on Level 2 and 206299 on bounded 202. Each subsequent mark adds 487483 modulo 524288. Using door reports alone misses 438,185 steps on Level 2 and 437,351 on bounded 202 among 524,290 differences, at either priority. After the first comparison, **0 could count feeder receipts alone** and obtain the same sequence. The construction supplies no new entropy. Any counter with this odd step and the same decoder would pass the frequency tests.

## Why two is different from three

For a total $s$, use bits 1 through 9 if $s$ is even, bits 10 through 18 otherwise. Bit 0 is least significant. Each adjacent pair of nine-bit words occurs twice. To see this, fix the starting parity. At an even start the first word fixes the low nine bits of $\lfloor s/2\rfloor$. The step to the odd mark adds a known carry, so the second word fixes the other nine bits. At an odd start the first word fixes the high part and subtraction recovers the low part from the second. The odd step visits every residue. The same proof applies to any odd displacement over a complete period. Always taking the lower word leaves only 1,024 different adjacent pairs.

Thus over these starting marks two adjacent trials give exactly the product law for any two fixed preparations, including a second question chosen from the first reply. This statement uses only the detector interface with fresh copies, no access to source marks or trial numbers and no earlier history. The first trial's permitted results carry no information about the second word. For balanced inputs the [one-group proof](../PROOF.md) then gives the same two-trial distributions. The source clock itself, if disclosed, predicts the words.

At displacement two the low three bits advance by 0, 1 or 3 modulo eight with counts 231936, 30208 and 262144. D’s U writer alone repeats its order 231936 times. The outlet comparison above also distinguishes the balanced mixtures without inspecting any writer. This excludes the fresh-trial interpretation of this protocol. The marginal agreement relies on a designed decoder. Deriving that preparation from the repair of the source and detector together remains open.

## Can a different decoder erase the memory?

Fix a single question on **positive L**. At [D000](../PANELS.md) keep D’s three writer orders and the first U receipts on A, B and C. The [local table](detector.py) gives 32 records of probability $1/128$ and 32 of probability $3/128$. Under fresh draws, each three-record word would occur an odd multiple of $1/4$ times per $2^{19}$ starting marks. Every deterministic decoder with this period gives an integer count instead. Summing the absolute errors over $64^3$ words and dividing by twice the number of starts bounds total variation from the ideal triple law below by **1/16**.

On balanced L the 64 records are uniform. For four successive records at that setting, any such source can visit at most $2^{19}$ of $64^4$ equally likely words. The total variation distance is at least **31/32**. These are bounds on exact distributions over a periodic source with uniformly counted starts. Ordinary finite samples drawn from a fresh random source also have integer counts. The argument uses the specified repetition and cannot reject a random source from rounding alone.

Run `python3 -IBS read.py` here. With NumPy and a C compiler, `python3 -IB acquire.py` and `python3 -IB outlet.py` reproduce the archives.
