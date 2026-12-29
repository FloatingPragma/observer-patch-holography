# Can the two stations date the signed passage at constant rates?

On the +⅓ return, pilot 33358343 and middle observer 33358336 take turns asking one another for a paid reply. On the −⅓ return the pair is 32674310 and 32674305. **Each round trip fits within one receipt interval at its initiator. On the intact passage the first encloses two complete receipt intervals at the middle, and the reverse inquiry can enclose three at the pilot.** No choice of two positive constant durations per receipt, clock offsets or unequal clock rates can date these records causally. Moving the same three pilot receipts after the reply restores a constant-rate fit. [Bilateral journals and priced panels](books.json.gz) · [Independent reader](read.py)

The first inquiry starts before the single science grant. The existing middle–tip guide carries the signed increment through the same first three payments as in the [previous clock experiment](../README.md). The middle answers the opening mark after the third payment, or after clearance in the source-off control. This answer also opens the reverse inquiry. The pilot checks that its last receipt came from the middle. A matched gate asking for its other neighbour refuses every reverse answer.

To vary the wait, an outer neighbour makes three complete turns. Each buys one receipt at the pilot. We place all three before the reverse reply or all three afterward, with the same grants, pilot issues and driver issues in the pair. These operations follow the entire science prefix. Both door orientations, both signs and all source-off controls reproduce on bounded Level 202 collars of widths 3 and 6. Each of the eight starting records agrees exactly with its earlier archive through the first middle-to-pilot payment, including all twelve stations' priced tasks at every science cut. [Registered comparison](PLAN.md) · [Native acquisition](acquire.py)

| Science preparation | Whole middle intervals inside first inquiry | Whole pilot intervals inside reverse inquiry | Could both keep constant periods? |
| --- | ---: | ---: | --- |
| Return, three early pilot receipts | 2 | 3 | No. At least one longest/shortest ratio is ≥ √6. |
| Diversion, three early | 1 | 3 | No. At least one ratio is ≥ √3. |
| Return or diversion, one early | 2 or 1 | 1 | No, including the one-against-one case under strict event order. |
| Return or diversion, same three late | 2 or 1 | 0 | Yes. The reader gives an explicit dating on each guide. |
| Source off, three early | 0 | 3 | Yes. The middle can have the longer receipt period. |

**Why the counts constrain the rates.** On the intact early arm the pilot sends the first mark after its receipt 1 and gets the answer on receipt 2. The middle gets the mark on 1, receives the science increment on 2, receives its return on 3 and answers afterward. In reverse, the middle sends that answer after its receipt 3 and receives the pilot’s reply on 4. The pilot receives the inquiry on 2 and replies after receipt 5. These enclosures use only local order and the actual sender–recipient pairs. The two issue events can fall anywhere inside their own receipt intervals.

Write U and L for the longest and shortest consecutive receipt durations on each named station in a causal dating. The two inclusions imply U(pilot) ≥ 2L(middle) and U(middle) ≥ 3L(pilot). Multiplying yields the √6 bound. It compares each clock with *its own* shortest interval, so changing the size of either station’s unit cannot remove it. At one interval against one, a strict causal fit would require each of the two constant periods to exceed the other. [Finite bound](ReciprocalRate.lean)

The reader also compares **every causally ordered pair of receipts** at the two stations. It sets one pilot interval to 1 by choice of unit and solves exactly for the middle’s period and offset. With the three receipts moved late, the intact return admits middle dates 9/8 + j/4 and pilot dates i, where i and j are the respective receipt counts. With the source off and three early receipts, 4j − 5/2 and i work. These are separate feasible datings. An independent physical duration for the pilot’s first round trip remains open.

The gravity team measured another reciprocal pair at 43 and 91 on bounded Level 202 opening 1500. Their enclosing counts 2 and 1 and inner counts 8 and 8 give a factor of at least 8/√2. Here the advantage is the preserved, separately priced signed-work passage and its source-off control. Neither result calibrates a rate at the other pair. OW-03 frequency rigidity and a clock for OW-02 recoil remain open on these readings.

Run `python -IB acquire.py` with the simulator environment and `python3 -IBS read.py` with the standard library. From RER's `Lean/` directory, run `lake env lean /absolute/path/to/ReciprocalRate.lean`.

The [receiver-side timing experiment](turnaround/README.md) places the same third observer inside both paid turnarounds. Its notebook distinguishes all four early/late settings while both endpoints' door sequences agree.
