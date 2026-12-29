# Which facts do both sides of a boundary record?

On opening 1500, two groups can distinguish histories even when every payment across their shared doors is identical. At depth 5, look at the door between 1 and 4. When it records two alternating round trips from 1 with payload 31, ask inner observer 17 who sent its first fresh receipt. “32” agrees exactly with exterior observer 4 answering “15” about its own first receipt. The two possible preparations produce both answers. With three such round trips use observer 37's first receipt from 56 on the inside and the same question at 4. Observers read their own pages in local order. They can state both tests without knowing who was funded.

The reader compares all 16 ordinary clearings on each of openings 1500 and 1502. One unit went to 0 or 3. Each of 9, 4 and 6 could also receive one unit independently. The data are the fresh journals up to clearance. The cohort on a given side consists of all its homes touching that boundary. A two-sided door transcript identifies the door and gives the payload and direction of every crossing in the order recorded independently by both endpoints. The reader verifies both copies. It imposes no ordering on distant doors.

| Opening and depth | Ordered door classes | Common cohort classes | Common classes of entire interior and exterior | Entire interior classes |
|---|---:|---:|---:|---:|
| 1500, 3 | 6 | 9 | 12 | 16 |
| 1500, 4 | 11 | 11 | 12 | 16 |
| 1500, 5 | 8 | 10 | 10 | 16 |
| 1502, 3 | 6 | 6 | 6 | 6 |
| 1502, 4 | 8 | 8 | 8 | 8 |
| 1502, 5 | 8 | 8 | 8 | 8 |

To find the finest deterministic fact available separately to both groups, join two preparations if either group's complete fresh journals coincide. Take connected components. A common answer must be constant along every edge. Conversely, either group can identify the component from its journals given the supported comparisons. The calculation uses no donor labels to join observations. A component decoder inferred from a training menu can require a table of supported observations. Here there is also a direct decoder for the boundary cohorts.

## Reading the additional information on the journals

The following flags supplement the door records. Outside its gate each flag is false. Each gate's complete word has payload 31 on every entry. An arrow points from payer to payee. “Page” counts fresh local entries from 1.

| Depth | Gate and complete door word | Inner answer | Outer answer |
|---:|---|---|---|
| 3 | 19→34 twice, then 34→19 | 19's page 4 pays 34 | 56's first page receives from 35 |
| 3 | 20→9 then 9→20 | 19's page 3 differs from a receipt from 8 | 6's first page pays 19 |
| 3 | 25→42 then 42→25, twice | 31's page 3 receives from 50 | 6's page 3 pays 1 |
| 5 | 1→4 then 4→1, twice | 17's first page receives from 32 | 4's first page receives from 15 |
| 5 | 1→4 then 4→1, three times | 37's first page receives from 56 | 4's first page receives from 15 |

The corresponding answers agree on **all 32** clearings. On their pooled support, with opening and background both hidden from this decoder, the shared doors plus these flags reproduce the entire maximal common cohort partition, with **15, 19 and 18 classes** at the three depths. The doors alone give **12, 19 and 16**. The flags were selected by inspecting 1500. On 1502 the door words suffice at all three depths, and no auxiliary flag turns true. The frozen reader subsequently failed on opening 1508. Across the two held openings its reconciled answers carry exactly the information in the doors. [Held challenge and counterexample](held/README.md) Applying the gate to a complete transcript requires a way of establishing an end of reporting. Pooling an entire cohort or region here reads its archived pages. An actual delivery protocol for the pooled answers remains a separate physical test.

## Which entropy did the apparatus establish?

Choose donor 3 with probability p independently of the eight equally weighted backgrounds. Let B = −p ln p − (1−p) ln(1−p). At any 0 < p < 1 the exact Shannon entropies in nats are as follows. Entries list depths 3, 4 and 5 in order.

| Opening | Door entropy | Common cohort entropy | Common whole-region entropy | Whole interior entropy |
|---|---|---|---|---|
| 1500 | (5 ln2/2, ln8+3B/8, ln8) | ln8 + (1,3,2)B/8 | ln8 + (4,4,2)B/8 | ln8+B at all three |
| 1502 | (B+(1+p)ln2, B+2ln2, B+2ln2) | Same as the doors | Same as the doors | Same as the doors |

At p=1/4, B′=ln3. On 1502 the doors at depth 3 distinguish more backgrounds when 3 receives the unit than when 0 does. Hiding the background therefore changes the slope to **ln6**, even though the donor remains fully recoverable in both cases. On 1500, dropping the interleaving of the two directions makes every door slope zero. A signed total of crossings gives zero donor slope on both openings.

If all three optional homes are publicly funded, the 1500 donor slopes for depths 3, 4 and 5 are (0,ln3,0) from the doors and common cohorts, (ln3,ln3,0) from full interior/exterior common facts and (ln3,ln3,ln3) from the interior alone. Observers 0 and 3 belong to all three interiors. Their settled local net payments identify which received the grant. On 1502 all four choices give the full donor bit at the same fixed background. Thus even on identical preparations the instrument and the side of the cut matter. The preparation supplies the probabilities. The records establish which settings the instruments can distinguish. Identifying any of these classical entropies with the physical regional entropy in a fixed-volume gravity theorem needs an additional implication.

Replay with `python3 -ISB read.py /path/to/annular_balance`. In a subdirectory of annular_balance, omit the path. The reader prints all partitions and probability counts. Setting 2m labels donor 0 and 2m+1 labels donor 3 at background mask m. A pooled setting on 1502 adds 16. For each class with donor counts a,b, its probability at p=1/4 is (3a+b)/(4n), where n is the number of equally weighted opening/background pairs. The output gives its exact contribution through those counts and the entropy slope as the logarithm of a rational divided by n. [Native records](../books.json.gz) · [Acquisition](../acquire.py)

A [positive witness in the retained interior](INTERIOR.md) identifies the donor without a deadline and gives a sign test that distinguishes the proposed regional entropies.

Counting complete inside and outside records fixes the [saturating reference and its nonzero entropy exchange](stock/README.md) on the finite menu. Observers 0 and 3 can [share the donor verdict on an identified payment](report/README.md).
