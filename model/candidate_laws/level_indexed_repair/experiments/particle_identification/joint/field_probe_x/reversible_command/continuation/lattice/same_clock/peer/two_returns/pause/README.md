# Can the grant act by waiting?

**2a · A joint measurement at P.** One stream stays fixed while the other moves through all four positions. No whole number of reference contacts explains this as a later start of one clock. Allow fractions of a contact and a clock with additional internal memory can reproduce every reading. The [finite calculation](PROOF.md) bounds how much energy that explanation would require, even if the internal state never repeats.

## P's experiment

Use both [boundary placements](../PLAN.md) on the same width-five Level 202 patch. P is 662994 or 1728332. Its neighbouring reference H is 662999 or 1728345. P, H and D begin at 321, the two branch pairs at one, all other stations empty and all hands at zero. P counts its direct receipts from H. At the complete intakes containing receipts 2, 5, 8, 11, 14, 17 and 20 give **two units to F**. In trial k give only the first k of these seven grants. Release the remaining payments normally and let the system settle. See the [predictions](PLAN.md) and [original controls](../README.md).

Between H contacts 25 and 88 inclusive, P keeps a pair of bits for each complete intake. Did S pay? Did F pay? At the first placement the following eight answers repeat eight times.

| Number of grants | Slow branch S | Fast branch F |
|---|---|---|
| 0 or 4 | 10010100 | 11101110 |
| 1 or 5 | 10010100 | 11011101 |
| 2 or 6 | 10010100 | 10111011 |
| 3 or 7 | 10010100 | 01110111 |

The same shifts hold on the other placement. The earlier single grants at F and Y after contact 16 give exactly the k=1 and k=3 pairs. Each sequence separately has the same distribution under a uniformly unknown starting position. The joint sequence identifies which of the four relative phases P received and the starting position within the eight-contact turn. Four grants restore the two sequences on this interval. This says nothing about restoration of all the other books.

The [price of 360 issues](WORK.md) gives the two phases in seven groups. P only needs to know whether each bill increase is odd. Six complete pairs can agree and predict different costs for the next group.

## The eighth grant rules out one delay

If each grant merely advanced a single clock by **one eighth of a contact**, a sufficiently detailed clock could fit all eight trials above. An eighth grant would then advance the entire pair by one contact. We [reserved a follow-up](PLAN.md#after-reading-the-first-seven-grants) with the eighth grant after H contact 23. At **both** placements, the [new records](eighth.json.gz) for contacts 33 through 104 agree with the free pair in **72 of 72** cases. The one-contact prediction from the free book at 34 through 105 fails in **63 of 72** cases per placement.

## What that costs a proposed clock

Assume a closed quantum predictor that answers the two questions sharply from a fresh preparation whenever queried. Give successive H contacts an equal proposed local duration δ. Let e be the predictor's mean energy above its ground times δ divided by h. Only the two bits and the proposed timing enter these bounds.

| How a predictor distinguishes the preparations | Necessary e | Example e that works |
|---|---:|---:|
| One clock and a separately prepared setting | 7/16 | 7/16 |
| One clock, three starting delays spanning at most eight contacts, original books | ≥ 1.295 | 23/16 |
| One clock, four such starting delays, adding the two-grant book | ≥ 1.780 | 31/16 |
| One clock, fixed delay of at most eight contacts per grant, through seven grants | > 2 | 63/16 |
| Same restriction, including the eighth grant | > 9/4 | 71/16 |
| [Through sixteen grants](LEVELS.md), including the longer check | > 17/4 | 135/16 |

The last three examples cover the repeated F grants. The [proof](PROOF.md) gives the assumptions and constructions. In particular, a clock with just eight distinguishable positions cannot freely absorb the extra phase as a timing offset. A controller that independently changes an arm remains possible at a much lower clock budget. A classical controller already does this in the [local calculation](../COUNTS.md).

**No energy was inferred from the cost of the grants.** These are restrictions on competing explanations of P's records. An independent upper bound on the energy of the same closed predictor, together with a duration for δ, could separate them. The actual apparatus receives payments. Its records establish neither a closed quantum source nor proper time, and the joint phase alone has a classical explanation.

## How much clock memory is necessary?

[Eight more grant counts](LEVELS.md) raise the exact minimum from 72
to 136 distinct occupied energies for a sharp predictor using one
fixed delay. The new records test contacts 57 through 104 on both
placements. A separate setting still allows a 32-position model.

Asking for [all operations and omissions](GRID.md) excludes a
delay of one direct flight on all three proposed grids. A finer
delay still fits both nine-position accounts of the flight time.
With [59 positions per contact](FLIGHT.md) one flight per grant
works even if every delivery takes the same time. Two such
clocks assign flights that differ by a factor of three.
With free phases and no budget ceiling every fraction of a
contact strictly between zero and one half remains possible
apart from 39 exact ratios. Even the [least possible number
of occupied energies](FLIGHT.md#does-the-smallest-predictor-select-one-flight)
allows flight fractions of 1/17 and 2/17. Both clock shapes
transfer to the measured source intervals at 16 and 7.

## Replay

Run `python3 -IBS read.py` for a standard-library replay of the original histories, [fourteen new payment histories](pulses.json.gz), the [two further tests](eighth.json.gz), the distinguishability checks and the numerical constants in the proof. With the reference dependencies, `python3 -IB acquire.py` repeats the new native releases and checks the archives, including reversed enumeration of independent work. [Native acquisition](acquire.py) · [Independent reader](read.py)
