# Two junctions question the same release

**Observers 0 and 1 together identify 1,066 of 1,216 unknown one-unit releases and 30 of 32 blanks on a single history per trial.** They reach all 1,096 identifications after five challenges each. A sixth pair of challenges completes an exact cycle of the paying doors. Repeating this policy indefinitely leaves the same 152 cases ambiguous. [Measured readings and all remaining alternatives](readings.json)

### 2a and 2b · Which records can be compared?

Use 16 fresh, complete Level 0 openings, seeds 6000–6015, both receiving priorities. Each station has one retained unit at clearance. For each possible grant at one of the 38 working stations, or no grant, predict the full books at 0 and 1 from **the same walk** through the calibrated next doors. As the excess moves from one station to the next it changes the doors that the next challenge will meet. Freeze the forecasts before the native science runs. [Enrollment](PLAN.md) · [Measured opening directions](calibration.json.gz) · [Frozen words](forecasts.json.gz)

After the scientific release clears, the laboratory admits a unit at 0, clears it, then admits a unit at 1 and clears it. Repeat until each has made 24 challenges, then give each a 25th local admission to close its reading. Observer 0 opens a segment only at its own grant. Observer 1 does likewise. Each records the sequence of its own outgoing and incoming directions in every segment. Observer 1’s book before its first grant can already include payments from 0’s first challenge. Its final scored segment can include payments from 0’s closing challenge. Neither observer gets a boundary, timestamp or label when the other admits a unit. Pooling means comparing their two records for the same enrolled trial with each observer’s challenges numbered locally. The common preparation, admission order, clearance service and exchange of the two books are supplied. No conversion to elapsed proper time enters the comparison.

On seed 6000, standard priority, donor 16, observer 0 starts its questions at entry 205, receipt credit 101, and closes at entry 349, credit 161. Its entire reading permits donors **1, 16 and 33**. Observer 1 starts at 209/103 and closes at 353/163. Its alternatives are **16 and 19**. Only 16 fits both, fixing its calibrated six-bit parity panel to 29. On the same opening donors **29 and 30** give the two observers identical directional readings despite their different panel values, 30 and 23. The calibration identifies a discrete source property. An electric-charge interpretation requires a separate physical response.

| Reading at 24 challenges | Unique scientific donor (of 1,216) | Unique scientific parity panel (of 1,216) | Confirmed blanks (of 32) |
|---|---:|---:|---:|
| Observer 0 | 658 | 666 | 18 |
| Observer 1 | 710 | 728 | 22 |
| Both books | 1,066 | 1,066 | 30 |

All 39 hypotheses, including the blank, compete in each row. Local admission of a scientific grant at the hub is readable. Giving the reader an explicit flag for that admission changes none of the scores at any budget. If the observers pool only their total issues and receipts from the opening of the science measurement through their respective closing admission, they identify 206 donors and zero blanks. Over the **24 challenge segments alone**, both observers issue exactly 84 payments and receive exactly 60 in every trial. Those totals cannot distinguish any two sources. [Paired native books, local grants and cycle records](books.json.gz) · [Record-only comparison](check.py)

### 1 · Why more repetitions cannot break these ties

On each of the 1,248 native histories, take the bilateral books from scientific clearance through six grants at 0 and six at 1. At every station, count issues by direction, receipts, and the admitted grants. Every working station completed an integer number of full turns, its holding returned to one, and every internal transfer matched its receiving record. Observers 0 and 1 each paid seven times on **each of their three doors**. Across the other stations the corresponding counts vary from two through five. At this point the holdings, ready doors and the next scheduled grant agree with the start of the cycle for that trial. Induction over the deterministic paid walk repeats the same directed contacts on every later six-pair cycle. The complete native datasets verify four cycles of the locally segmented words; each has least period six. The two stations need not agree on a clock for this argument.

The recurrence concerns paid and received **directions** under this fixed admission policy. The notebooks keep growing, and a different funding sequence can probe different doors. The success of separate-copy measurements cannot be transferred to the two questions interacting on this common bank. [Single-receiver comparison](../held/README.md)

On opening 6000, sources 16 and 19 left observer 1 with the same two candidates. In a paid follow-up, observer 0 returned different identifications, and both observers recorded agreement in each trial. [Two-way reports on the alternating bank](../serial/report/README.md)

Run `python3 -IBS check.py` for the independent record check. With the candidate’s native requirements, run `python3 -IB acquire.py freeze` and `python3 -IB acquire.py measure` in this folder to reproduce the forecasts and the common-history measurements. [Native acquisition](acquire.py) · [Joint walk](words.py)
