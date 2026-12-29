# Can 13 and 26 each assign a fixed duration to one receipt?

Observer 26 sees two ticks at 13 fit inside one of its own. On the next exchange the roles reverse. **If each caller maximizes proper time over its round trip, even giving the two observers different clock calibrations cannot make every receipt a uniform tick.** They can still count returns from their partner. That second clock ticks every third receipt here, and its physical period is an independent measurement.

## What the two observers record

On ordinary level-indexed repair, take the gravity team's bounded Level 202 opening 1503, placement 11, and the 36th release at 47. One freely forwarded unit pays the entire flight. These are **all six** mutual transfers between 13 and 26 during that release. Each line gives the payer's own date and the recipient's own date. Their clocks can have different origins. The final two tickets are the ordinary crossing used in the prompt-return control. [Preparation and archive](../../../../../../../experiments/transverse_survey/reciprocal_beams/boundary_range/free_return/README.md) · [Prompt-return control](../PROMPT.md)

| Payer → recipient | Payer's door, ticket number | Credit at issue | Credit at receipt |
| --- | --- | ---: | ---: |
| 26 → 13 | 2, 655 | 1960 | 1968 |
| 13 → 26 | 0, 658 | 1970 | 1961 |
| 26 → 13 | 2, 656 | 1963 | 1971 |
| 13 → 26 | 0, 659 | 1973 | 1964 |
| 26 → 13 | 2, 657 | 1966 | 1974 |
| 13 → 26 | 0, 660 | 1976 | 1967 |

For the first round trip, 26 receives on 1960 and sends to 13 on that credit. Observer 13 receives on 1968, reaches 1970 and pays back to 26. The answer reaches 26 on 1961. Thus one full receipt interval at 26 encloses two full intervals at 13. Now follow the second and third tickets. This time **13** waits one interval, 1970→1971, while **26** goes through two, 1961→1963. Every successive pair of tickets gives this one-to-two comparison. The reader checks the receipt preceding each launch, including launches where credit stays constant between receipt and issue. It does not assign a duration to that intervening service. [Reader](read.py)

## What a clock calibration must satisfy

Consider a reconstruction in which the caller's worldline maximizes proper time between the receipts bracketing its round trip. This holds for an inertial caller in one Minkowski chart without winding. The journey to the partner, along the partner's worldline, and back is a causal competitor. Consequently the sum of the two inner proper durations cannot exceed the outer proper duration. Apply this assumption separately to 26 and 13. If one receipt always lasted a positive duration *a* at 26 and *b* at 13, the first round trip would require **2b ≤ a**, and the second **2a ≤ b**. No choice of positive *a* and *b* satisfies both. [Finite implications in Lean](CrossedClocks.lean)

There is a quantitative test for a future standard. Let each observer's **spread** be its largest implicated gap duration divided by its smallest. When both callers maximize proper time, the two spreads multiply to at least four, so **at one observer the longest gap lasts at least twice its shortest**. If both clocks instead have constant individual periods, a competing causal path at one of the two outer intervals must accumulate at least twice its caller's proper time. The proof also gives the joint bound when both rate variation and departures from maximality are allowed.

## A clock made from repeated meetings

Observer 13 receives from 26 on credits **1968, 1971, 1974**. Observer 26 receives from 13 on **1961, 1964, 1967**. Each counts two complete returns with three local credits per return. Both can read this ratio directly, without knowing a distance or a signal speed.

Two controls show precisely what the ratio leaves open. Assign the six matched issues the times (0, 1, 2, 3, 4, 5) in an auxiliary reconstruction and let each corresponding receipt follow half a unit later. Both return periods at each observer last two units. Moving the last two issues to 6 and 7 gives periods of two and four, with every notebook entry identical. For each choice the checker fits **all 2,809 received transfers** by placing the stationary working observers at distinct, sufficiently close points and fitting the remaining event times in their recorded order. Both controls respect a finite speed ceiling. Their times, travel speeds and positions are supplied examples. [Executable checks](read.py)

## Can the incoming neighbours supply the calibration?

Consider giving each observer a different duration for each ordered pair of arrivals. For example, a gap from an arrival from 13 to an arrival from 45 at observer 26 could always have duration *a*. Two earlier releases on the same settlement let 13 and 26 test this proposal. Each enclosure below follows a single freely transferred unit within its own release. The proposed rule must give the same duration to like windows across releases. [Ticket and compact-book checks](door_pairs.py)

| Release | Outer gap | Inner gap | 26's full window | 13's full window |
| --- | --- | --- | --- | --- |
| 15 | 26, 1916→1917 | 13, 1935→1936 | `fd f8 fc` | `fc f9 fd` |
| 27 | 13, 1952→1953 | 26, 1940→1941 | `fd f8 fc` | `fc f8 fd` |

At 26 the two arrivals are from 13 then 45 in both trials. At 13 they are from 24 then 4. Place the two landmarks at rest a distance *d* apart in the same inertial reconstruction and let *c* bound signal speed. Write *a₁₅*, *a₂₇* for the two durations at 26 and *b₁₅*, *b₂₇* for those at 13. A causal path must reach the inner observer and get back on each trial. Therefore **a₁₅ ≥ b₁₅ + 2d/c** and **b₂₇ ≥ a₂₇ + 2d/c**. Adding gives a directly testable bound:

**(a₁₅ − a₂₇) + (b₂₇ − b₁₅) ≥ 4d/c.**

A fixed scale for each pair of incoming doors at each observer makes the left side zero. Such a scale rules out every positive stationary separation for these releases. The full three-word windows at 26 also agree. At 13 the middle word records payment through door 1 on release 15 and door 0 on release 27. A clock sensitive to that difference could assign it a longer duration on release 27. An independently ranged separation would put a lower bound on the required change. [Finite range budget](CrossedClocks.lean)

The numerical bound needs the common rest frame. A weaker test uses proper durations in a single Minkowski chart without winding. Assume the two outer intervals maximize proper time, the inner intervals have positive proper duration, and at least one connecting leg has nonzero spacetime displacement. Then at least one of the nesting inequalities is strict. In the rest frame of the timelike displacement between the inner endpoints, adding any nonzero future causal displacement strictly increases its Lorentz length. The inner observer's elapsed proper time is at most the length between those endpoints. Equal durations for corresponding door pairs would now require both *a ≥ b* and *b ≥ a*, one strictly. The records alone establish the two enclosures.

### Fit the middle word, then test the dates

Give each observer a table of durations indexed by its first receipt door, its intervening payment door and its final receipt door. There are 27 possible triples per observer. On opening 1503/11 a fixed positive integer table fits all 249 receipts at 13 and 26 across the 64 releases. It gives increasing dates on each of the **110** occasions when the same paid flight takes one receiver to the other in succession. The fit also preserves the archive's release order. Only comparisons within a flight are scored as causal predictions.

To test predictive power, fit a separate table on releases 1–32 and freeze both tables of durations and their clock origins before scoring releases 33–64. Of 55 held changes of receiver on a single flight, **34** come out in the observed order, **one** has equal dates and **20** reverse. Both fits use positive durations of at least one auxiliary unit and require at least one unit between successive anchor dates. They minimize the sum of table entries under those conditions. These fit choices leave the underlying physical unit open. The held tally evaluates the specific frozen fit; a different minimizing table could predict differently. [Exact integer checks and optional refit](word_periods.py)

The fit to **all 64** releases faces an independent test on adjacent placement 1503/10 with the same seed. Keep its durations and allow 26 to choose any new clock origin relative to 13. Grant 7 takes 26 at credit 1903 to 13 at credit 1926 and requires the offset to be **below −17**. Grant 57 takes 13 at credit 2009 to 26 at credit 2011 and requires it to be **above −12**. A different rational table fits placements 10 and 11 together. Frozen on the other fourteen placements, that particular table fails the within-flight order test on all fourteen, even with independently chosen clock origins.

**Could any such table work across the placements?** Eleven actual crossings at placements 6, 8, 10, 11 and 12 give an exact answer. At each crossing take the date of the later receipt minus the date of the earlier receipt on the same freely paid path. Each difference must be nonnegative in a shared causal dating. Write each date as that observer's origin on that placement plus the durations of its own successive three-word windows. The integer weights in the [certificate](word_periods.py) are all positive. Summing the eleven weighted differences cancels **every clock origin and every window duration except one**. The sum equals **−5 times the duration that 13 assigns to `fc f9 fd`**. The compact payloads are identical throughout these histories, so using the complete three words also leaves this identity intact. A positive duration for that observed receipt gap is impossible under the proposed rule. The check uses exact integer counts and no optimizer.

This excludes a positive, stationary common dating from just the three-word window and the site's identity, with a fixed duration rule across preparations and independent clock origins on each. It leaves calibrations that use a longer local history, an independent rhythm, or different motion free to be tested. Predicting causal order is a necessary condition for this clock interpretation; elapsed physical durations still need a standard.

**Observer measurements and shared causal order (2a, 2b).** This comparison rules out one use of the receipt clock for OW-02, OW-03 and OW-26. A recurring counter at a named landmark is available for these two periods. A comparison to an independently calibrated rhythm on the same occurrences is needed to establish its frequency rigidity, and an identified excitation with a separate energy measurement is needed to relate that frequency to rest energy.

Run `python3 -IBS read.py --json` here to recover the six tickets and check both stationary controls. Run `python3 -IBS door_pairs.py` for the two earlier releases and `python3 -IBS word_periods.py` for the fitted clocks and held comparisons. In the candidate's Python environment, `python -IB word_periods.py --refit` rebuilds each optimization from its training prefix and checks the objective value. From the repository's `Lean/` directory, run `lake env lean <path-to-CrossedClocks.lean>` to check the finite implications.
