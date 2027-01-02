# Counting the pulses with a third observer

**2a and 2b · OW-03/30.** On the [seven preparations](../README.md) observer 14 counts only its payments to 13. For every single or duplicate grant there are **four** such payments between successive pulse marks at 11. For the two different grants together there are **two**. They can check this by comparing contacts afterwards, however long any message waited. A different preparation gives the same readings at all three observers with twice the work saving.

[Recorded releases](../records.json.gz) · [Replay](read.py) · [Order bounds](../../clocks/README.md)

## What the three observers can agree on

Use the complete Level 0 opening 1744 with placement 1 and stock four. Clear each optional grant, A at 34 or B at 37, separately. Fund 1 at launch, then 0 on its second new receipt. Both get 240, or either one gets 402 with the other still at 240. After loading there are no bids during the pulse measurement.

At 11 record + for each receipt and 0, 1, 2 for issues to 14, 18 and 0. Mark the final posting of either `++12+++` or `+20+++1`. In the first case the next issue to 18 carries the reading, in the second the marked issue itself does. Observer 18 marks an increase of five or increases of four then three on the direct credit reports from 11. The marked payments match by ordinal. Observer 14 ignores the reports and counts a tick each time it pays 13.

On AB the marks at postings 308 and 323 of 11 fall after issues 122 and 128 respectively at 14, each before that worker's very next issue. The tick counts at the marks are therefore 40 and 42. Observer 18 sees the corresponding pulses after its own issues 121 and 127.

| Preparation | Bids saved | Mark at 11 | Ticks of 14 at the mark | Issue count of 18 at reception |
|---|---:|---|---|---|
| Blank | 0 | none | — | — |
| A | 1 | 323 | 42 | 127 |
| B | 1 | 308 | 40 | 121 |
| AB or BA | 2 | 308, 323 | 40, 42 | 121, 127 |
| AA | 1 | 308 | 40 | 121 |
| BB | 1 | 324 | 42 | 126 |

For each of three further repetitions add 30, 4 and 12 to the last three columns respectively. The [job](../../README.md) prices the saving independently after clearance by the extra bids needed for a probe at 26 to give 13 and 16 at least three receipts each. Calibrate with A. On these starts a saving of $q>0$ predicts a gap of $4/q$ ticks of 14 between successive marks at 11.

## Why a tick cannot slide across the mark

Match payments by direction and ordinal. Take the last receipt from 14 through the mark at 11 and the first issue back to 14 from the mark onwards. On the book of 14, the sending issue of the former precedes the mark and the returning receipt follows it. There is **no issue of 14** between that sending issue and that receipt. These two direct comparisons alone fix the tick count in every order consistent with the books. They date the mark at 11. The later arrival at 18 need not have the same tick count.

The retrospective check replays all 42 releases at both priorities combined, including all 192 marks. To check arbitrary [admission dates](../../README.md#why-arbitrary-payment-dates-work-on-1744), use the same 4,363 reachable configurations under full payouts. On each of seven cycles take three consecutive copies, testing marks in the middle copy. Both priorities and all fourteen starting positions give the direct brackets and the same gaps, including the two cycles for BB. Translation by one copy advances 14 by twelve issues and four ticks. This extends the **gap** prediction through any funded repeating stretch with a full copy on either side. The absolute dates in the table apply to the listed releases only.

## What can change independently

Use 240 at both sources and the same detector windows. These controls work at both priorities.

* **13 then 37** gives the saving, marks and receiver dates of B. The first mark is compatible with either 40 or 41 ticks. The next admits 44 or 45. Hence even the gap could be three, four or five. The [order bounds](../../clocks/README.md) include every path. Each choice of these ordered cuts on the tick chain extends to the full order.
* **20 then 37** reproduces the saving, marks and tick counts of AB. At 18 the pulses come after 121 and **128** issues, then repeat twelve issues later. The gaps alternate seven and five.
* **23 then 37** reproduces B’s marks, tick counts, matched payment numbers and reception dates. It saves **two** bids. Thus the three readings together still fail to determine [the work price across sources](../../work_scale/README.md).

The third clock uses a separate contact with the same underlying supply. This gives a check on frequency in observer counts. Changing elapsed waits is still possible, and two interleaved trains can still supply the double rate. An independently timed rest mode and its wavelength remain open.

Run `python3 -IBS read.py` here.
