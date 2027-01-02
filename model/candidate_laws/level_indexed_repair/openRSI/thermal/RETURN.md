# Which receipt at 23 comes from 40?

**2a and 2b · Bounded Level 202 opening 1486 · OW-19, OW-26 and OW-27.** Hide observer 23's entire book. Three counts at other workers agree across two [continuous histories](STREAM.md). A comparison of the collector payments then predicts whether 40 pays 23 on its **fifth or seventh receipt** in a specified group. This is a local clock reading. It gives no duration in seconds.

[Stored books](streams.json.gz) · [Complete comparison](receipt_return.py) · [Eight-worker reader](standalone.py)

## What to read before opening 23's book

Use group 26. As in every group, admit one unit at each of 21, 38, 10 and 3 in order, clearing after each admission. Repeat five times. Number these twenty grants from one. The extra payment after the group lies outside the reading.

Give the reader just three counts and one comparison. The counts are

| Worker | Question | Answer on both histories |
|---|---|---:|
| 21 | How many receipts during grant 6? | 2 |
| 38 | How many receipts during grants 5 through 16? | 6 |
| 40 | How many issues to either collector door during grants 1 through 8? | 1 |

For the comparison, at 19 and 40 count issues through collector door 0 minus issues through collector door 1 within each four-grant block. Call these signed totals $X_i,Y_i$ for $i=1,\dots,5$. Read the **worker's own issues**. Collectors need send no report. In particular do not give the reader the time of 40's working payment back to 23. Form $z=\sum_i X_iY_i$.

Start the withheld count at 23 immediately before grant 1 of this group. Ask where the unique payment from 40 lands among its nine receipts. The prediction on the three common counts is

| Comparison in this group | $z$ | Predicted receipt at 23 | Cleared starts |
|---|---:|---:|---:|
| One block in which both ends collect | 1 | 5 | 4 |
| No such block | 0 | 7 | 8 |

Thus the reader can use just the presence of a shared block, with no convention for which collector door is positive. The signs in the table use the recorded order. A block is a group of four interventions, without any assumption that its events are simultaneous.

## How the variance fixes the comparison

For each history use the 260 block totals, excluding all 52 interventions between groups. Both signed sums $X+Y$ and $X-Y$ have zero mean. Write $S_+,S_-$ for 260 times their respective population variances. From the other 51 groups the combined cross product is $-1$ on both histories. Therefore
$$
 z=(S_+-S_-)/4+1 .
$$
This follows by subtracting the squares block by block. If a sign convention changes, change the sign of the other groups' contribution as well.

| Extra grants going to 19 | $S_+$ | $S_-$ | Predicted | Observed |
|---|---:|---:|---:|---:|
| After groups 26 and 52 | 208 | 208 | 5 | 5 |
| After groups 25 and 52 | 206 | 210 | 7 | 7 |

Both commands and both priorities give these readings. The corresponding stored streams agree through admission 524 and again from 547 onward. Group 26 occupies admissions 526 to 545. The observer keeps its own running clock throughout. Counting from the group boundary only selects an interval on it.

## Why the three counts matter

The [cleared reports](../phase_marks/DOORS.md) give 2,080 possible starts. For each start, replay the twenty single grants using [the door rule](standalone.py). Only one worker can have a surplus at once. The previous issue at each worker fixes its next door. The replay checks return to the same doors, nine receipts at 23 including exactly one from 40, and two opposite collector signs in distinct blocks at each end. Reversing priority only renumbers the payers on single admissions.

Exactly twelve starts match the three counts. The table above exhausts them. If one count is hidden while the other two and $z=0$ are held, the possible receipt numbers become

| Hidden count | Possible answers |
|---|---|
| 21 | 5, 6, 7 |
| 38 | 2, 3, 5, 6, 7, 8, 9 |
| 40 | 4, 7, 8 |

Hiding the comparison alone leaves both 5 and 7. Each input matters for this particular report.

**An alternate check.** If 23 shares its numbers of receipts on grants 9 through 12 and 11 through 14, respectively 2 and 1, and 40 shares its signed exit total $-1$ on grants 1 through 8, eight starts remain. Two each give $z=-1,0,1,2$. Only zero gives receipt 7. The others all give 5. This version keeps the payer at 23 hidden but uses two counts from its book.

## What is independent?

The first prediction uses no page at 23. The variance and the block comparison use the same payments. Neither is a new physical cause of the return. On the twelve selected starts, even the single bit “did 40 collect on the first grant?” gives the same split. The complete sequence of signed collector exits at 40 alone selects 23 starts on the main history and nine on the shifted history. All starts in each class give its reported receipt.

That shortcut is limited. Across all starts, 71 of the 110 distinct sequences at 40 fix the answer. Even pooling both complete sequences leaves 37 of 1,230 classes ambiguous. For example, collector signs $+,-$ on grants 4 and 9 at 19, and 6 and 11 at 40, with no other collector hits at those ends, permit receipts **2 and 9**.

The grant boundaries, clearance, access to completed books and choice of counts are supplied. The comparisons were selected on the archive. The hidden reading is a retrospective check, with no claim of a prospective or statistically independent trial. The variance formula needs the other groups' contribution. The short shared-block version needs just the twenty grants given its prepared start. Both use readings at 19 and 40 outside the six central workers. A physical energy budget confined to those six would have to account separately for the drive, coupling and readout at the two ends. No calibrated mass, path, angular deflection or gravitational time difference follows here.

Run **python3 -IBS receipt_return.py** with Python 3.10 or later. The script checks the stored digest, enumerates the starts and computes each forecast before decoding the held payer list. Use **python3 -IBS standalone.py** to reconstruct all 13,104 admissions.
