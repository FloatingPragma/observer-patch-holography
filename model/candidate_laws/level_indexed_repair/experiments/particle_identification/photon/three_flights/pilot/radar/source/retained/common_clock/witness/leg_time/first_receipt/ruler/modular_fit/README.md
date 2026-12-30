# Can the observers share a time calibration for their local credits?

Observer 1950 receives two pilot payments per repeating block and observer 62737 receives three credits. Both can describe their own receipts as evenly spaced in one common dating, with every paid transmission taking the same positive duration d, **exactly when 0 < d < 1/3 of a 1950 pilot period**. Giving observer 62742 an evenly spaced credit clock as well already makes the stationary fit impossible. Allowing every transmission to take a different positive time restores a fit with 751 uniform local clocks if either 62737 or 62742 can assign different durations to its own successive gaps. [Test plan](PLAN.md) · [Recorded block](../feedback/period.json.gz) · [Exact replay](read.py)

The record comprises 752 local books, 2,280 entries and 1,140 matched payments. In this test each dated event advances by exactly two 1950 pilot periods when its book repeats. A selected home receiving c times per block assigns a time 2/c between successive receipts, including across the repeat. Each home chooses its own origin. Credit counts, counterparties and local order are recorded. Stationary dates, a uniform physical duration per local credit at the selected homes and the relation between receipt and transit duration are hypotheses. [Native repetition certificate](../feedback/README.md)

| Homes with uniformly spaced receipts, including 1950 | Transit hypothesis | Result on every book |
|---|---|---|
| 1950 and 62737 | One duration d | All and only 0 < d < 1/3 fit |
| Add 62742, with or without 62832 | One duration d, or variable positive durations | Impossible |
| All 752 | One duration d, or variable positive durations | Impossible |
| All except 62737, or all except 62742 | Variable positive durations | Both fit with every transit and local entry gap at least 1/18 |

### The two payments that bound d

Use zero-based local entry numbers. Write F for 62737, R for 62742 and B for 62832. F receives from R at slot 0, issues to B at 1 and receives B's return at 2. At B the issue follows the receipt. The two transits and two positive local waits must fit inside one uniform F credit gap of 2/3. Thus d < 1/3. For sharpness the reader constructs full rational datings at d = 0 with local gaps at least 1/6, and at d = 1/3 allowing zero local gaps. Any convex mixture of these assignments gives distinct local dates and positive transit for the corresponding interior d.

### Why F and R cannot both have uniformly spaced credits

Read from F's receipt 0 through its next copy. F receives two more credits at 2 and 3, then issues at 4 and at 5. Its issue at 5 reaches R at 4. R receives at 5 before issuing at 0 in its following book, which pays F's next receipt 0. The full loop occupies one block, of duration two. The two F credit gaps and the one R credit gap would already use 2/3 + 2/3 + 2/3 = 2. The records also require three strictly ordered local steps and two paid transits. The argument allows each transit to have its own positive duration.

In particular, if F stays uniform and all transits last d, R's gap from receipt 4 to 5 must be **less than 2/3 − 2d**. With variable transit, one full-book example has only R nonuniform. Its three successive receipt gaps from slots 2, 4 and 5 are 25/18, 1/18 and 5/9. In another example only F is nonuniform, with successive gaps of 11/18, 1/3 and 19/18 from slots 0, 2 and 3. The named gaps can distinguish the two datings if an independent physical comparison measures them. The circulation argument assumes the common two-period advance. [Finite affine clock comparison](../finite.py)

### How large a clock correction does an equal transit require?

Keep 1950 uniform. Let ε bound the deviation of every other credit gap from its local uniform value 2/c. A second group of relays places a lower bound on this deviation. Observe the following three receipt gaps, all inside one book.

| Observer | Slots | Uniform value |
|---|---|---:|
| 63206 | 0 to 4 | 1 |
| 63156 | 3 to 4 | 1 |
| 63152 | 1 to 2 | 2/3 |

The middle gap equals the first plus the third plus the durations of three locally ordered steps when all payments take the same time. Those steps are 63203 at slots 3 to 4, 63159 at 2 to 3 and 63201 at 1 to 2. In the sum of the six signed payment comparisons each copy of d cancels. Thus 1 + ε > 1 − ε + 2/3 − ε, giving **ε > 2/9 of a pilot period**, for every common positive d. The reader checks every directed entry in this identity.

This threshold is sharp when d is free. At ε = 2/9 the reader constructs a limiting dating with zero transit and some coincident entries. A second full assignment has d = 1/4, positive local gaps of at least 1/100 and ε ≤ 2. By convex interpolation, every tolerance strictly greater than 2/9 admits some positive common transit and strictly ordered local entries. Run `python3 -IBS read.py` to reproduce the rational datings and telescope the three finite certificates. The result tests physical interpretations of steady local credit clocks on this preparation. It leaves the recorded order and modular increments intact.
