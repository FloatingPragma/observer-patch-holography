# Ten fixed preparations on opening A

**2a · Use [the same opening and instructions](MARKS.md) for each separate question.** P is payment and R is receipt. Count entries at observer 0 from the new local grant, starting at one.

| Remote pair | 4 at 4,7,8 | 10 at 18,22 | 17 at 4,5,22,30,39 |
|---|---|---|---|
| 19,19 | PRP | PP | PPPRP |
| 19,29 | PPP | PP | PPPPP |
| 19,23 | RRP | PP | RPPPP |
| 23,14 | RPP | PP | RRPPP |
| 7,19 | RRR | RP | RPPRP |
| 7,14 | RPP | RP | RRPRP |
| 10,14 | RPP | PR | RRRPP |
| 23,23 | RRP | PR | RPRPP |
| 10,61 | RRP | PR | RPRPR |
| 7,10 | RPP | RR | RRRRP |

The [original four](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/four/stream/local/late/WAITS.md) use a receipt at four for X and a payment at seven for Y. The pair (7,19) gives XY=10 like (19,23). Entry eight is a receipt on (7,19) and a payment on (19,23). This gives five answers with identical channel counts.

The entire four-unit report at 0 agrees for (23,23) and (19,23), and for (10,14) and (23,14). On ten units each of these two comparisons gives receive then pay versus pay then receive at entries 22–23. Within each comparison all other directions, channel totals and marks agree.

## How many directions must 0 read?

On seventeen units the last column gives ten distinct answers with fixed channel totals. Four direction readings suffice if 0 can choose where to look next. Read 4, 5 and 22. If the answer is RPR, read 39. Otherwise read 30. Three binary answers cannot separate ten cases.

Five fixed positions are necessary. Number the data rows from one. Each of these pairs differs in direction at precisely the indicated entries. The five sets are disjoint.

| Rows | Entries |
|---|---|
| 1 and 2 | 30, 33 |
| 2 and 3 | 4, 7 |
| 3 and 4 | 5, 8 |
| 3 and 8 | 22, 25 |
| 8 and 9 | 39, 40 |

This counts directions consulted, assuming 0 can count entries. The grant and response word are unchanged by which positions are read. Run [panel.py](panel.py) with `python3 -IB panel.py` to reproduce both traversals and both priorities and compare the first four reports with the original archive.
