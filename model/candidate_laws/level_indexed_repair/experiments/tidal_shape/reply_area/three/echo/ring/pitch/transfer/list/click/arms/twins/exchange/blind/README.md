# When the retained payments first differ

**2a and 2b · Bounded Level 202, seed 1486.** Can 23 tell where the single unit started? In the [previous experiment](../READOUT.md) the relay could already tell before the probe. Here **the prior payer and issue lists at 23 agree** across two placements and three operations at a fixed opening. At one intake, counting the side arrivals gives the answer under either active operation. Moving one grant suppresses this reading.

**Which record?** With 19 and 40 registered, the incoming marks already differ at 23 before the joint reading, even though 23 keeps no mark in its journal. [Registering 23 with 38](MARKS.md) reveals the placement on their first direct payment. [A second experiment](../FRESH.md) requires agreement even on the incoming sponsor marks.

[Native records](books.json.gz) · [Reader and acquisition](blind.py) · [Opening selection](../README.md) · [Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=blind-intake)

## One intake to watch

Place a unit at either 21 or 38. Give 19 and 40 the usual 600 units each. Each sponsor counts one turn per three issues. Relay 23 counts an intake each time it receives from 40, grouping arrivals between runs of issues.

At 23 find the first intake numbered at least 25 with arrivals from both 38 and 10. **Count seven more intakes.** On that intake count the arrivals from those two sides. One means 21. Zero or two means 38. The reader needs neither the opening nor the active operation label.

For example, start 40 first with doors 00020101 in the order 19, 8, 21, 38, 23, 10, 3, 40. The reference coincidence occurs at intake 27. At intake 34 the following payments reach 23.

| Operation | Single at 21 | Single at 38 |
|---|---|---|
| A | 38 alone | Neither |
| B | 10 alone | Both |
| C, control | 10 alone | 10 alone |

## Which operation?

Each operation costs five units. Give the indicated grant after the group first bringing its recipient to at least the stated number of receipts. Each recipient uses its own records. The thresholds below use $m=23$.

| Operation | Four units | One unit |
|---|---|---|
| A | 8 at $2m-1$, one receipt later if its first issue used door 2 | 38 at $m$ |
| B | 21 at $m$ | 10 at $m-2$ |
| C | 3 at $m$, one receipt later if its first issue used door 2 | 10 at $m-2$ |

No grant goes to 23 or either sponsor during the test. Under C the full signed journal at 23 and the sponsor readings at 40 agree across placements through the recorded window. Observer 19 can still distinguish them later.

## Two intakes suffice without payer labels

In the selected intake and the next one each side pays once under every operation. A single list restricted to that pair is always 10 or 01. Forget the starting position and all such lists agree up to a cyclic shift, even with the operation known. Shifting both lists together preserves whether the two payments coincide.

Observer 23 can use its **own issues**. Across those two intakes it pays four times. For the first placement it issues two then two. For the second it issues one then three under A and three then one under B. Under C it always issues two then two. Once the window has been found, one bit recording whether 23 issued a triple suffices, with no need to retain the side identities. The clock selecting the window remains an input. Keeping the first position can restore information about a single side.

This is an exact **relative phase of two payment trains** over two intakes. Write $X=x_0-x_1$ and $Y=y_0-y_1$ for the differences of the two side counts. These are the alternating Fourier components. Each has squared magnitude one. Calling the issue counts $N_0,N_1$, the sponsor contributes one each time, so

$$
(N_0-N_1)^2=(X+Y)^2=2+2XY.
$$

Interchanging the two intakes changes both signs and leaves the reading fixed. The two phases are aligned for a triple and opposite for two equal payouts. This result concerns two recorded trains. A quantum experiment would also have to identify the alternatives and establish the outcome probabilities for those alternatives under the specified preparation.

## An equal-count test with no weighting assumption

Watch five intakes starting at the decision. In **every active trial** each side pays exactly twice. Record one if the side pays during an intake, zero otherwise.

| Single | Operation | From 38 | From 10 | Coincidences |
|---|---|---|---|---:|
| 21 | A | 10100 | 01010 | 0 |
| 21 | B | 01100 | 10010 | 0 |
| 38 | A | 01100 | 01010 | 1 |
| 38 | B | 10100 | 10010 | 1 |

**Zero coincidences means 21. One means 38.** This count needs no operation label and is unchanged by rotating the two lists together. A detector need only retain whether a coincidence occurred during the five intakes. The totals on each side also agree between placements over all 160 intakes within each operation.

One stream can still carry information. Even after forgetting absolute positions, the two arrivals from 38 are adjacent or separated by one intake. The cyclic lag-one coincidence count measures that distinction. The two arrivals from 10 are always nonadjacent. Keeping the gap at 38 **and** the operation label identifies the placement. With unequal hidden operation weights that gap is informative statistically. With equal use and no label, each placement gives each gap once.

## Why the individual streams do not give it away

Take one A and one B trial for each placement. Keep every entry of each side's arrival list, including absences and intake numbers from 1 through 160. The entire list from 38 for A with 21 equals that for B with 38, and conversely. The list from 10 matches between placements within each operation. Thus each side alone has exactly the same two lists, even with the early history retained. The [earlier split](../SPLIT.md) failed this check.

The joint count works trial by trial for **any** mix of A and B. Equal individual distributions require equal use of A and B, or some equivalent balancing. In fact, with a common fraction $p$ of A trials, the probability of an arrival from 38 at the selected intake is $p$ versus $1-p$. Revealing the operation label also defeats the individual ambiguity.

Write $s=1$ for 21 and $s=0$ for 38. Put $a=0$ for A and $a=1$ for B. The arrivals from 38 and 10 at the selected intake are exactly $(s+a \bmod 2,a)$. Ordinary routing of these two bits suffices to explain the result.

## Limits and checks

The same table holds on all ten matched openings, both receipt priorities, and at $m=47$ with 32 more intakes added to the wait. For the opposite arm replace (21, 38, 8, 23, 10, 3, 19, 40) by (10, 3, 23, 8, 21, 38, 40, 19). For a decision at intake $n$, each sponsor's own issues, receipts and carried marks agree in all six trials through its turn $n-1$. These are local cuts. They impose no shared time.

The comparison uses the signed book of 23 and reports registered between 19 and 40. Other registrations, the sources and the grant recipients can have more information. In particular, a side's arrival list excludes the rest of the relay journal. The laboratory supplies the openings, placements and grants, selected by exploring schedules. A classical routing explanation remains possible. These records establish a joint timing measurement and leave quantum phase, outcome probabilities and physical frequency calibration open.

Run `python3 -IBS blind.py` here. With the simulator dependencies, `python3 -IB blind.py --native` repeats the 240 trials in both service traversals and checks the archive.

## How far the prediction extends

Use $m=23+3j$ for any integer $j\ge 0$, with $600+10j$ units per sponsor and $160+4j$ recorded turns. After the reference coincidence wait $7+4j$ intakes. The same table and the individual list equalities hold throughout the extended records.

The [checker](repeat.py) matches all 120 prefixes at $m=23$ to the [four-turn recurrence](../repeat.py). From turn 24 to turn 28 every door and interior balance returns, each sponsor spends ten net units, each carried count rises by two, and the two relays receive six payments each while each side payer receives three. First doors are already recorded. Every grant threshold still lies ahead at turn 28. Raising $m$ by three raises each threshold by exactly that recipient's receipt increase. Therefore after the extra four turns the remaining grant conditions and service agree, with a common offset of two on both carried counts. Taking the larger of two carried counts preserves that offset. The first 28 turns remain unchanged in the measured streams, including the reference coincidence. Inserting the same four intakes before the original comparison preserves every matched pair of lists. Induction gives the claim with enough memory. The archived $m=47$ runs also check the delayed operation inside the original 160 turns with the original funding.
