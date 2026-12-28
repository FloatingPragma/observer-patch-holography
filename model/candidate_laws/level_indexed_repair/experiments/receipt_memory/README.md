# How much of the second timestamp must Ada and Bea keep?

**One bit on receipts at register 25524 suffices.** Delete the second payee’s credit and the two preparations give identical shortened reports at all 81 appointments. Keep its parity at that payee and a single calibrated rule restores every delivered frame in both preparations. This tests information in two agreed reports. The physical journal, live checkpoint and repair stay unchanged.

[Plan](PLAN.md) · [Replay](check.py) · [Results and both reports at appointment 40](results.json) · [Instrument](../../DETECTOR.md)

Run `python3 -B check.py --verify` here with NumPy. The reader regenerates the two matched early-mail arms on complete Level 5, placement 3, through final confirmation. The later settlement lies outside this comparison. This is a retrospective test of an existing detector.

## 2a and 2b · Who can tell what happened?

Ada sends the first page on her credit 7, Bea receives it on her credit 10 and Ada gets it back on her credit 8. Now either leave the apparatus alone or fund one turn at donor 25531. The second pulse fires. The next three stamps are Ada 9, Bea 11, Ada 10 in both arms. These are two local sequences. No subtraction across readers measures an elapsed time.

At appointment 40 the second receipt reads door 2, payee 25524, gate debit 21. In ordinary mail the payee signs credit **14**. With the donor, it signs **15**. Both observers can read the difference from the second page even though their own delivery stamps agree. At the first echo neither page contains this information.

The decoder sees both shot reports and the readers’ delivery stamps. The gate and payee copies of each receipt agree. Rebuilding both with the original serialization reproduces **324 frame hashes** across 162 trials. Delete the second payee credit in both copies. Withhold digests, route logs, private appointment, funding and arm label. A participant watching the donor or retaining other traffic has a different experiment.

## The exact cost of forgetting

Use the equal census of 81 appointments in each arm, an explicit weighting assumption. Let K give the shortened report distributions and Q the originals. The two rows of K, one per preparation, coincide even appointment by appointment. The originals differ on exactly 36 appointments. Every difference is one extra credit at 25524. On that subset the two arms have disjoint reports, as the calibration below shows. Thus the total variation distance between the Q rows is 36/81 = **4/9**.

By §124, every single randomized decoder R of K gives identical rows KR. Reproducing Q in both arms is impossible. By the triangle inequality the larger reconstruction error in total variation is at least **2/9**. Drawing between the two conditional completions with a fair coin attains that bound. With equal prior odds of a donor turn, the best decision about the arm has error **1/2** on K and **5/18** on Q. These are exact finite risks conditional on the weights. Natural occurrence rates remain unknown.

## The smallest repair to this report

For each of the nine first-page classes, set aside both arms of that class. Calibrate on the other 72 ordinary appointments. All nine calibrations give the same rule for a second receipt with gate debit d.

| Payee | Predicted ordinary credit |
|---|---|
| 25592 | floor(d/3) + 5 |
| 25574 | floor(d/3) + 7 |
| 25524 | floor(d/3) + 7 |

One gate turn pays each neighbour once. In this menu the extra donor turn reaches only the last of these payees, once. At that payee, increment the prediction if its parity disagrees with the transmitted bit. On the reserved classes this recovers **162/162** reports including both copies of the stamp. Suppressing the bit and assuming ordinary mail misses **36**. An ambiguous shortened report has two distinct completions, so any exact code must distinguish at least two symbols there. No extra symbol is needed at the other payees.

This bound holds for this question and menu. A second extra turn, altered route, third pulse or feedback from a later request would require a new comparison.

## What this says about the search report

**Access and choice are different.** In [the executable](../../detector.py#L270) the appointment digits are read before the first pulse. Both arms acknowledge the same first page before the optional donor acts. The donor flag is an argument to the program. Neither reader chooses a new optical setting after agreement. A preset controller explains every observation here. The independently exercisable late setting in §§125 and 139 remains open.

**Entropy and gravity.** Give the donor arm probability p independent of the appointment. In the shortened reports the arm is invisible. In the full reports it is revealed on a fraction 4/9 and otherwise leaves the prior unchanged. The extra information about the arm is exactly (4/9) h₂(p) bits, where h₂ is binary entropy. Changing the report changes this information while leaving both readers’ delivery stamps fixed. This tests whether the reports separate preparations for A3. No independently measured fixed proper volume, area, stress or gravitational response has been identified on this apparatus.
