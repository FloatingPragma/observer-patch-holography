# Changing one payment time reverses the phase reading

**2a and 2b · Bounded Level 202, seed 1486.** Advance the four-unit grant at 8. The amounts, recipients and initial placement stay the same. Over two intakes at 23, each side still contributes one payment and 23 still issues four. The change reverses whether 23 issues three in one intake. **Observer 40 can tell which happened from three reports** without being told the setting, the source position or the time of the comparison at 23.

[Ordinary records](books.json.gz) · [Advanced records](advance.json.gz) · [Reader](advance.py) · [Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=phase-flip)

## The switch and its two readers

Start with [operation A](README.md) and one extra unit at 21 or 38. For A, worker 8 receives its grant on reaching $2m-1$ receipts, one later if its first issue used door 2. Under D lower that threshold by one, or by two if its first issue used door 1. Always finish the group of incoming payments before granting. The single grant at 38 keeps its threshold $m$. The settings were selected by exploring local grant times.

At 23 use the [same two intakes](README.md#two-intakes-suffice-without-payer-labels). In the example with 40 first, doors 00020101 and $m=23$, these are intakes 34 and 35. The last two columns are read at 40. It counts a turn for each three issues and writes down the latest receipt number at 19 reported to it.

| Setting | Initial unit | From 38 | From 10 | Issues at 23 | Reports at 40 in this example | Increments |
|---|---|---|---|---|---|---|
| A | 21 | 10 | 01 | 2, 2 | 15, 17, 18 | 2, 1 |
| A | 38 | 01 | 01 | 1, 3 | 16, 16, 18 | 0, 2 |
| D | 21 | 10 | 10 | 3, 1 | 16, 18, 18 | 2, 0 |
| D | 38 | 01 | 10 | 2, 2 | 16, 17, 18 | 1, 1 |

**How 40 finds the three reports.** Number the gaps between successive returns starting at one. Starting at gap six, look for the first gap of two turns or the first pair of consecutive one-turn gaps ending there or later. For a gap of two, take the receipt ending that gap and the following two receipts. For a pair of ones, take the three receipts bounding the pair. **A repeated report means aligned arrivals and a triple at 23.** Otherwise both increments are positive and the arrivals are opposite. The increments in the table hold in every tested opening, even when the receipt numbers change. This reader was found on the panel. It uses the registered reports. The turn gaps alone coincide in three of the four cases.

## What stays equal

For a fixed placement, advancing the grant leaves every one of the 160 arrival bits from 38 unchanged. From 10 only the selected two bits change, from 01 to 10. Before those intakes the complete signed record at 23 and the earlier return times and reports at 40 match for all four preparations. The sponsor on the other side, 19, can already see the change of setting. There is no claim that every observer lacks the information.

Make one trial of each row of the table. In the aligned pair of trials and the opposite pair, **each individual side has precisely the same two full arrival lists**. In particular either side has an arrival in the first bin in half the trials in each class. The two lists together distinguish the classes perfectly. This is an exact comparison for the balanced preparation. The reversal and the detector at 40 work trial by trial even if the weights change. Choosing equal weights, or withholding the setting and placement, is part of the preparation. These are two paid signals. A classical change in their relative timing accounts for the observations. The experiment leaves open the probabilities of exclusive alternatives for a single quantum excitation.

## Domain and controls

There are ten matched openings including the reflected arm, two receipt priorities, two thresholds $m=23,47$ and two placements. All **80 paired comparisons** reverse the result at 23. The three-report rule agrees on all 160 histories. Both service traversals reproduce the records. [The equal-cost control C](README.md) removes the distinction between the placements.

The [four-turn recurrence](repeat.py) extends the comparison to $m=23+3j$ for nonnegative integers $j$, with the [corresponding funding and observation window](README.md#how-far-the-prediction-extends). The advanced thresholds still come after turn 28 in the base case. Inserting the repeated block adds six receipts at 8 and three at 38, exactly the threshold changes. For the local search at 40 it inserts two consecutive gaps, one and three in their former order, before the first trigger. The reports on the remaining word all increase by two. This preserves the trigger and both report increments for every insertion.

Run `python3 -IBS advance.py`. With simulator dependencies `python3 -IB advance.py --native` repeats the advanced runs. `python3 -IB blind.py --native` repeats the originals and controls.
