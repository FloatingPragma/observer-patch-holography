# One free return lets a receiver compare two arm clocks

An outside observer received one unit along either of two equal-length approaches. Its first receipt disclosed a clock reading from the occupied arm. When the same unit returned through both arms, a downstream work witness could tell **whether two independently prepared clock offsets were equal in all four settings**. The other return paid the same witness for the same task and left one setting unreadable. [Protocol](PLAN.md) · [Paid books](books.json.gz) · [All four clock comparisons](readings.json)

## 2a · What the witness reads

Use the six-register circuit of the earlier proper half-turn experiment on the prepared complete Level 202 sphere. H0 through H5 are local names for successive positions on that circuit. H2 and H5 are the two native reporting clocks. B is the first outside observer, D is the final capture station and W is the work witness. Their physical addresses and door rosters are in the books. [Registered geometry and both half-turns](../../../../matter/spin/README.md)

Each clock starts at zero. To set H2's offset to one, put three extra units at H1. It pays all three neighbours, including the vacant H2. To set it to zero, place one unit directly in each of those three vacancies. Do the same independently at H4 for H5. Every setting uses six units. The payer hands complete a turn in the paid settings. Stocks and ready doors agree before release, and all source labels are zero. The clock readings differ because a neighbourhood payment advances its recipient's clock whereas a local deposit does not.

Release one fresh unit at H0. Three paid steps clockwise or counterclockwise take it to H3, which pays B on the same door, ordinal 1. B then pays back to H3. Both flights eventually fill D via the same H2 → D ticket, ordinal 1. A fixed additional unit at D sends an actual payment to W, again on ordinal 1. W reads the two latest clock reports **on its own first receipt**. A separate closing payer ends the trial at W's second credit. With no release, the same challenge gives W only the closing payment at its first credit. Directly filling D gives one task with reports (0, 0).

| Offsets at H2 and H5 | W's reports after 7 payments to D | W's reports after 13 payments to D |
| --- | --- | --- |
| 0, 0 | (2, 0) | **(2, 2)** |
| 0, 1 | (2, 0) | **(2, 3)** |
| 1, 0 | (3, 0) | **(3, 2)** |
| 1, 1 | (3, 0) | **(3, 3)** |

## 2b · Which paid history allowed the comparison?

- On the shorter path, H0 → H1 → H2 → H3 → B → H3 → H2 → D. H2 receives twice. H5 never pays out a clock report on this flight.
- On the longer path, H0 → H5 → H4 → H3 → B → H3 → H2 → H3 → H4 → H5 → H0 → H1 → H2 → D. Both clocks receive twice. The second H5 report and the second H2 report arrive together at D. Each is the clock's own offset plus two.

At B's first receipt the two reports are (1 + H2 offset, 0) on the first approach and (0, 1 + H5 offset) on the other. For four equally enrolled settings, **every decoder of B's own first record succeeds on at most two**. Flipping the unused switch changes the correct equality answer while preserving that record. The same argument holds at W on the seven-payment flight. On the thirteen-payment flight W simply compares the two received integers. Moving either reporter to an untouched register restores the two-in-four bound while preserving the actual work. With both reporting clocks active and equal enrollment of both launch orientations, the best score at W is six in eight. These exact fractions concern the enrolled measurement protocols and the local records available at B or W.

The experiment answers the arm-setting question with one undriven return after launch. The successful return pays its way through both arms and brings their clock readings together. An absorber at B would end that comparison after one arm. The two launch paths are separately prepared and H3 retains which neighbour paid it. OW-07 still requires a phase-sensitive rotation or exchange measurement, and OW-03 and OW-30 require a freely evolving phase calibrated against energy. The results here give a concrete comparison for a proposed phase detector that also agrees on all four binary settings. [Scope of the path-phase tests](../README.md)

Run `python3 -IB measure.py` to repeat all 192 exposures on two physical collars. Run `python3 -IBS read.py` to reconstruct the paths, clock reports and optimal readouts from matched tickets, then check the deposit and blank controls. [Native acquisition](measure.py) · [Independent reader](read.py)
