# Where does the source difference go after collection?

Observer 3 can tell whether 3 or 12 released a single unit by seeing where its next payment goes. After an identical second release at 6 in both arms, 3's entire next four-payment route agrees. Observer 12 now pays different neighbours. When larger equal releases are made at 2 versus 36, every station can lose the mechanical distinction at once. The observers' earlier receipts still tell the two exposures apart. [Replay the measurements · OW-04](https://ldc.floatingpragma.ai/?view=openwave&experiment=equal-budget)

## One witness loses the source

Both preparations start from the same cleared, stock-four Level 0 bank on seed 1901, after observer 0's sixteenth calibration probe, at its receipt credit 136. Admit one extra unit at 3 in one arm and at 12 in the other. Wait for collection. Fund one fresh ordinary probe at a time, independently repeating the preparation for each of the 38 probe stations. Operators compare the payer's outgoing door with the receiver's incoming record and continue to collection. A working observer retains one unit at clearance. Only the newly funded excess can pay.

| Fresh measurement | Original release at 3 | Original release at 12 |
| --- | --- | --- |
| Probe from 3 after the first collection | 3 pays **0** at credit 132, entry 269 | 3 pays **12** at credit 132, entry 268 |
| Same measurement after one further ordinary unit at 6 in each arm | 3 pays **6** at credit 133, entry 271 | 3 pays **6** at credit 134, entry 272 |
| Probe from 12 after the same intervention | 12 pays **3** at credit 116, entry 236 | 12 pays **23** at credit 116, entry 237 |

Only observer 3's first door differs in the initial census. Afterwards, only 12's first door differs. The later probes from 3 follow the same four payments through to collector 32. Their first ticket to 6 even has ordinal 46 in both arms. Older entries and local credit counts can still distinguish the histories. This is a change in *where a new probe detects the difference*. The comparison supplies no continuous worldline for a new object between 3 and 12. [Local acquisitions](local.json)

The initial, fully acquired census covered all 703 unordered single-source pairs on each of two complete spheres. On seed 1901, 25 pairs differed at just one station's first door. From the paid routes of one identical further release at each of the 38 stations in turn, the finite balance predicts that the old witness's first doors agree in 352 of 950 comparisons. Its entire following probe route agrees in 29. On seed 1879, the corresponding counts are 133 of 304 and five. The selected example on each seed was then acquired again on the native service, including fresh probes from all 38 stations. On 1879, observer 5 loses its complete route distinction after a common release at 0. Observers 3, 11 and 12 then differ by their first doors. [Selection and controls](PLAN.md) · [Paid-route census](paid-books.json.gz)

## How much equal funding can erase every mechanical distinction?

Release a batch of the same size either at station 2 or at 36, from a fresh copy of the cleared bank each time. These two stations and dose 108 were selected from the contact map before reading the follow-up. Each comparison repeats all 38 single-station probes.

| Equal dose at either donor | Different first doors, seed 1901 | Different first doors, seed 1879 | Entire routes equal, 1901 / 1879 |
| --- | ---: | ---: | ---: |
| 1 | 13 | 19 | 1 / 0 |
| 107 | 22 | 14 | 0 / 0 |
| **108** | **0** | **0** | **38 / 38** |
| 109 | 15 | 12 | 1 / 4 |

The longest held probe on seed 1901 starts at 19 and takes the same 44 payments in both arms. Observer 19 pays 16 on its door 2, at local credits **206 / 167**, with door-ticket ordinals **70 / 57**. Observer 16 receives at its own credits **203 / 188**. Before that probe, collector 36 had reported **15 / 59** exits from the original exposures. On seed 1879 the longest held probe starts at 28 and repeats all 39 payments. Matching mechanical routes coexist with distinguishing historical and absolute-clock readings. [Directions, collections and held tickets](readings.json)

At an equal-door clearance the spendable balances and all next doors coincide. For any further *serial* protocol that grants one new unit at a time to the same station in both arms and waits for collection, future mechanical routes coincide by induction. Initial funding fixes the sole holder. Its next door determines the next holder and advances by one. None of the historical ticket ordinals, credits, masks or journal labels enters that choice. Feedback selecting different grants from the two old journals falls outside that comparison. [Native issue rule](../../../service.c)

### Why no smaller dose can do this anywhere on this graph

Let the columns of the integer matrix B represent complete three-door turns. Column u has +3 at payer u and −1 at each of its working neighbours, with multiplicity. Payments to the collector leave the working set. If the two cleared banks give identical subsequent first doors everywhere, the difference of their issue counts at each station u is 3 times an integer zᵤ. Every outgoing door then differs by exactly zᵤ issues. Local stock balance on complete collection requires

    B z = k (e_a − e_b)

for equal doses k at distinct a and b. Any later funding that was identical in both arms cancels from this equation. The least common denominator of the entries of B⁻¹(eₐ−eᵦ) must divide k. This is a necessary condition for every initial choice of doors on the given cleared graph. Exact rational inversion, checked by multiplying back to the identity, gives the following count.

| Necessary dose divisor | 108 | 162 | 216 | 240 | 324 | 648 | 2,160 | 6,480 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Distinct source pairs | 6 | 1 | 6 | 126 | 12 | 30 | 84 | 438 |

Thus a one-unit source difference always survives in at least one fresh paid door on this contact map after any identical further funding that fully clears. Which station can see it can change. The two 108-unit comparisons demonstrate that the *global minimum* is attained on these banks. The other pair-specific entries are necessary divisors. [Exact certificate and implementation](divisors.py)

### A quantitative reading after further activity

Pooled first doors also let observers distinguish 108 relative doses for the specified pair. At each station form the number d, in {0,1,2}, of forward steps from the second arm's measured next door to the first's. For the d swept doors add one at the payer and subtract one at each working payee. Sum the contributions into a vector p. The full difference in funding equals p plus Bz for an integer z, since a further signed full turn pays every door once.

The component of B⁻¹(e₂−e₃₆) at **station 8** is 23/108. Consequently (B⁻¹p)₈ modulo one equals 23k/108 modulo one, and 23 is invertible modulo 108. This reader needs only the proposed source pair, the contact map and the two maps of actual fresh paid doors. The proof holds for every nonnegative dose and any common subsequent grants ending at clearance.

In the held test on seed 1901 the laboratory added another 14 units across five stations after the initial collection, identically in the two arms. With those grants and all prior receipts withheld from the reader, initial doses **0, 1, 53, 54, 107, 108, 109** returned **0, 1, 53, 54, 107, 0, 1**. In a control, one additional grant at 2 versus 36 *after* the common treatment made the original dose of 53 read **54**. The pooled reading reports accumulated relative funding and cannot date it. Its period is an outcome on this finite contact graph, with a specified pair of donors and a repeatable bank. It provides no electric sign, particle species or mass. [Measured doors and held control](residues.json) · [Independent reader](residue.py)

## Reproduce

From this directory, use Python with NumPy and a C compiler.

    python3 -B measure.py
    python3 -B residue.py
    python3 -B local.py
    python3 -B cards.py

The first command reconstructs both complete native banks, compares the source-pair census and reacquires every held ticket. The second applies the common funding and the changed control. The third reconstructs the single-witness survey and reacquires the selected moved response on both banks. The fourth checks the viewer projection. The stored paid books list station-local words from the end of each opening and route strings in next-door order. In a detailed payment the fields are payer, door, payee, payer entry, payer credit, ticket ordinal, raw word, then the receiver's entry, credit and raw word when there is a working receiver. There is no shared elapsed-time axis. [Earlier unequal-budget controls](../README.md)
