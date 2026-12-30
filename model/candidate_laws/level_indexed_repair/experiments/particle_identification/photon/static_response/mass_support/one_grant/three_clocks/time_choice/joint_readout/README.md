# Three polarization readings from one returned grant

**Three observers read enough information to distinguish all eight source marks on one flight.** For each setting in isolation, the six pooled preparations reproduce a half-efficient Pauli measurement. With all three answers on the same trial, a single two-dimensional system cannot supply those probabilities to a common detector. The retained marks explain how this apparatus does it.

[Plan](PLAN.md) · [Level 202 books](level202.json.gz) · [Complete Level 1 books](level1.json.gz) · [Acquisition](acquire.py) · [Reader](read.py) · [Exact dimension bounds](DIMENSION.md)

## One exposure (2a, 2b)

On the [near ring](../README.md) use opening 232 and launch one grant at position 0 (32670721). Motor 32670723 pays three jobs per turn. Catcher 32670726 receives fourteen pilot payments, then the science payment on **credit 15**. Put the fourteen pilot deposits in external custody while the catcher pays back through 32670721. The no-science control cannot pay. The motor stops. Ring workers start with one resident each. Exactly one at a time can pass on the surplus until it reaches the rim. The lab then restores the held pilot deposits without serving the catcher again.

After this flight ends, choose one of three prepared reference donors separately for each of positions 1, 3 and 5. Each sends one newly funded payment along its own branch. On the original position-0 launch each ring worker receives the reference on credit three and sends its answer back to the rim. Three different payees read the answer on **their own first receipt**. The three probe purchases are separate from the one science grant.

| Ring worker | Payee on this launch | Reference for the joint reading |
| --- | --- | --- |
| 33358336 | 33358343 | AB |
| 33360896 | 33360903 | AC |
| 32676864 | 32676871 | AD |

The old [late plate rule](../../../../../../polarization/flight_analyser/complementary/passive/late_axes/README.md) reads two marks as +, four as − and anything else as unresolved (?). The reader uses only the new receipt at each payee for its sign. Every row below uses the three settings on **one copy**. No unresolved event is discarded.

| Source | AB | AC | AD | Source | AB | AC | AD |
| --- | :---: | :---: | :---: | --- | :---: | :---: | :---: |
| A | + | + | + | BCD | − | − | − |
| B | + | ? | ? | ACD | − | ? | ? |
| C | ? | + | ? | ABD | ? | − | ? |
| D | ? | ? | + | ABC | ? | ? | − |

The earlier experiment asked one question per flight. Here the first answer remains unchanged whichever two other questions are asked, including repeats. The same holds at the other stations across all 27 choices. Each mark is a supplied subset of A, B, C, D. A payment copies its payer's marks, and the receiver retains their union with its own. A probe reads the size of the union with its reference. This accounts for every sign.

## Separate the route from the ink (1, 2a, 2b)

* **Stop the return.** With the same source at 0, park at the catcher, after 0 → 5 → 4 or after 0 → 5 → 4 → 3 → 2. Respectively none, only 5, or only 5 and 3 give source-dependent answers. Each unvisited station answers + from the two reference marks alone. Suppressing the launch also gives three positives. A positive answer alone cannot certify a flight.
* **Change the source station.** On opening 232, admit at position $j$ after $13-j$ pilot turns and give the motor a turn before every outbound payment. All six paths give the same catcher word sequence at fixed ink. Sending the surplus back gives rim exit $j$ after $13-j$ further ring payments. These appointments align receipts on this pilot clock.
* **Change the guide.** Index doors by left, right, out. At the catch, arrange that position 0 is ready to pay left, positions 1 through $k$ right, and the rest left. The acquisition obtains this by choosing the opening before launch, with no later door edits. For all 21 combinations $0\le j\le k\le 5$, the return exits at $k$. Holding the launch site at 0 realizes every exit. Holding $k=5$ hides all six launch choices from that exit. For odd $k$ one reference feeder already holds a copy of the ink and joins the marks one payment earlier. All three answers persist. The reader follows the actual payees on each mounting.

The return initially walks left from 0 through 5 down to $k$ for positive $k$, turns right through 0 and continues to $k$ again. For $k=0$ it circles left to 0 then right to 0. The next available door there is out. Every ring worker receives the marks on either route. No subsequent proof needs the travel time in seconds.

Each mounting has 168 full prefixes and 32 control prefixes, each continued under 27 choices. The 5,400 continuations are exact comparisons on a finite menu. The native acquisition matches both Level 202 widths (4 and 6) byte for byte. Complete Level 1 reproduces the signs and routes. Only the compact words and stipulated clocks enter this comparison. The experiment does not equate all internal or historical reports.

**Particle implication.** The joint record separates a copied label from a bare polarization qubit as the sole input to the three tests. A photon with other accessible degrees of freedom or a guide retaining source information could also exceed that limit. Physical helicity, a natural preparation of the marks and a relation between energy and frequency remain open.

Run `python3 -IBS read.py` to check the archived books, or `python3 -IB acquire.py` in the native environment to replay all three mountings.
