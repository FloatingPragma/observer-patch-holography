# Two complete local histories and a later report

**2a and 2b · Bounded Level 202, seed 1486.** First place a single unit at 21 or 38. The two sponsors cannot tell which by the [outside comparison](README.md). Now make one of two four-unit payments, A or B, on the workers between them. Through a specified receipt, **either sponsor's entire local journal has the same distribution for the two placements** when A and B occur equally often. Comparing two gaps identifies the placement every time. A later report tells one sponsor the answer without pooling books.

[Records](paired.json.gz) · [Reader and native releases](paired.py) · [Earlier split](SPLIT.md)

## The first example

Use opening doors 00020101 in order 19, 8, 21, 38, 23, 10, 3, 40. Start 40 first. The two sponsors have 600 extra units each. Set $n=16$. For each grant below the payee waits for the end of the receipt group first reaching the stated number of receipts, then receives the grant before service. The sponsors themselves receive no new grants.

* **A.** At $3n$ receipts grant two units to 21, one to 38 and one to 10.
* **B.** At $3n$ receipts grant one each to 21 and 10. At $6n$ receipts grant two to 8.

Each sponsor counts a turn for three issues. Both stop reading at their own receipt 35. At 19 measure the gap in turns from receipt 32 to 33. At 40 measure the gap from 34 to 35.

| Single | Operation | Turn of receipt 35 at 19 | At 40 | Two gaps | Later advance at 19 | Later period at 40 |
|---|---|---:|---:|---|---:|---:|
| 21 | A | 69 | 69 | 2, 1 | 5 | 4 |
| 21 | B | 68 | 70 | 1, 2 | 2 | 2 |
| 38 | A | 69 | 70 | 2, 2 | 4 | 4 |
| 38 | B | 68 | 69 | 1, 1 | 4 | 4 |

**What can be distinguished?** At 19 the two A journals coincide through the stop and so do the two B journals. At 40 the A journal for 21 equals the B journal for 38 and conversely. These are equalities from the opening, including the grants, door choices, local clocks, contact ordinals and every carried partner mark. In particular, one sponsor alone has the same histogram for any function of its record, including sequences of earlier readings. The pair of gaps disagrees for 21 and agrees for 38. This comparison only requires matching the trial and the two designated gaps.

**What has to be supplied?** With one common A frequency $p$, the far gap is one with frequency $p$ for 21 and $1-p$ for 38. Equal exposure is necessary for the local equality and is an experimental choice. We tested both operations once per setting and placement. The joint decision works at any weighting. Disclosing the operation to 40 also gives it the answer. The local comparison excludes the operator's log and other workers' undelivered records. Classical routing and a shared choice suffice. These observations establish a relative timing comparison with balanced local histories. They leave the quantum origin of probabilities and coherent phase open.

## When one sponsor learns the answer

The mark carried back to 19 records the largest known receipt count at 40. Read its increase from 19's receipt 32 to 36. Four means 38. Two or five means 21. These are native reports, without a new message. The report can refer to a receipt earlier than 35 at 40. It need not copy the measured gap itself. The entire sequence of arrival turns at 19 across the run still agrees between singles at each fixed operation. The change of mark is essential here.

At 40 the equality of distributions breaks one receipt after the stop, with an overlap remaining. After two further receipts the supports are disjoint. On turns 152–159 the period at 40 is two for the gap pair 1, 2 alone and four otherwise. At 19 the period is always two in this window.

## Transfer and control

Use all ten [outside settings](README.md) under both priorities. For 10 or 3 occupied, replace 21, 38, 10, 8, 19, 40 by 10, 3, 21, 23, 40, 19 respectively. Call the sponsor playing 19 home and the other far. Let $z=2n$.

1. Home reads its gap ending at receipt $z+1$. At receipt $z$ it already knows which stop to use. If its partner mark is $z-2$, stop at $P=z+3$. If $z-3$, stop at $P=z+2$.
2. Far finds the same $P$ independently. Its gap ending at $z+1$ is three for the later stop and one for the earlier stop. Read the far gap ending at $P$.
3. Home checks the advance of its partner mark from $z$ to $P+1$, except when $P=z+2$ and receipt $z$ came on turn $2z$. Then use $P+2$. All earlier home journals at fixed operation coincide through the receipt before that answer.

The gap, advance and period columns hold for all 400 runs at $n=4,16,24,30,36$. The pilot and local rule came from examining the service. The periods use a window after the last transient in this panel. The openings and thresholds repeat related patterns. The counts are finite checks. They supply no conversion between elapsed times.

**Too early.** At $n=1$ the far histories through receipt five differ in distribution on all 20 settings including priorities. In the example opening, the final turn and partner mark are $(9,3)$ and $(10,4)$ for 21, $(10,3)$ and $(9,4)$ for 38. Turn alone still gives the same histogram. Including the mark defeats it.

Run `python3 -IBS paired.py` here. The archive includes the eight signed books, local grant cuts, both lists of reports and hashes of each expanded native journal through credits $z+1$ to $z+5$. The reader matches the full journal comparisons against the reconstructed ones. `python3 -IB paired.py --native` repeats both service traversals and checks the archived bytes.

[Why the comparison continues](OWN.md#why-the-comparison-continues) · [Replay both plans](https://ldc.floatingpragma.ai/?view=openwave&experiment=paired-phase)
