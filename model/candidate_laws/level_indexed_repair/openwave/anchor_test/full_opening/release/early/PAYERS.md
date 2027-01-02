# Six earlier bits from W's payers

**2a and 2b · OW-03 · whole Level 0 opening 5007.** On a free release, 22 and 28 together can distinguish all **36** positions of the [early response test](README.md). They use only the signs of their own earlier contacts. Six bits in the order their payments reach W suffice. The reader sees no destinations of W's issues, no payment numbers, no payer identities and no elapsed times.

This is a comparison of books. **The payments do not deliver the computed bits to W.** W's own free word is identical across these twelve bids at a fixed size and priority. Knowing which response the joint records predict requires access to the senders' records.

[Free words](../control.json.gz) · [Earlier intervention copies](../whole/books.json.gz) · [Other dates](books.json.gz) · [Matched remaining counts](matched.json.gz) · [Reader](payers.py)

## The free reading

Use the [twelve bids](../CONTROL.md#the-smallest-report-for-both-experiments) on the occupied opening. Pay 25 and the bidder separately, clearing after each. Give n units each to 0 and 1 together, n equal to 96 or 102. Let the release run without further grants. W is worker 35. Its receipts alternate between 28 and 22, each alone.

At each issue to W, the sender takes the seven entries **before** this issue, oldest first. Write I for any issue, R for any receipt. Both senders use exactly the same question. Report one if the seven signs are one of

    IIRIRRI    IRIRIRR    RIIRIRR    RRIIRIR

and zero otherwise. This set was selected retrospectively on the equal releases. To assemble the reports match each payment by its ordinal on the directed link. Keep the order of receipt at W, then drop those matching labels. The six reports through receipt t use only contacts preceding their respective issues. They can be registered on the original free books without making any intervention.

| Earlier xyz row | Bids | Reports at W's receipts 25–30 | If only the preceding sign I scores one |
|---|---|---|---|
| 000 | 10 | 000111 | 110000 |
| 010 | 3, 6 | 001111 | 111000 |
| 011 | 23 | 000101 | 110000 |
| 100 | 16, 19, 29, 30, 34 | 110100 | 001000 |
| 110 | 7, 20 | 110111 | 001010 |
| 111 | 14 | 110101 | 001000 |

The seven-sign column repeats from receipt **18 through n−11** inclusive on both priorities. At either adjacent receipt a bid breaks the pattern. The last column has least period six too on receipts 25–42. It separates positions on each known bid but merges rows.

All rotations of the six words in the seven-sign column are distinct. For example, ending on receipt 30 gives the listed word. Ending on receipt 31 moves its first bit to the end. Given any six consecutive reports inside the repeated region, look up this rotation to recover the row and the last position modulo six. This determines neither the absolute receipt number nor how close the release is to exhaustion.

## A difference after a common history

Bids **14 and 29** keep the entire free words at W and 28 identical, including an empty setup there. At 22 the setup is empty too. The first 28 signed contacts agree. With reversed priority even contact 29 agrees. Look at the intake containing receipt 15 at 22. After bid 14 it has both 13 and 21. After bid 29 it has only 21. The issue closing this intake is payment five from 22 to W, W's receipt ten.

This comparison distinguishes the rows 111 and 100. Their seven-sign columns agree except at the last position of each six. Their [second company bit](README.md#one-question-at-w) under the pulse agrees at every tested position. For a different check give three units on a copy at W's receipt 30. At W the next five company bits are **11001** versus **11000**. Thus 22 can predict the difference in the fifth answer from the earlier free intake.

## What the reports predict

At t from 25 through 42 on a copy, give W three units after the intake ending at t. Record one for each of the next five receipts with company in its intake and zero for a receipt alone. The six report bits through t select the following entry by row and position. Columns are labelled by the representative t in 25 through 30.

| Row | 25 | 26 | 27 | 28 | 29 | 30 |
|---|---|---|---|---|---|---|
| 000 | 00110 | 01100 | 01100 | 00011 | 00011 | 00110 |
| 010 | 00011 | 00110 | 01100 | 00011 | 00110 | 00111 |
| 011 | 00011 | 00110 | 01100 | 00110 | 01100 | 00111 |
| 100 | 01100 | 11000 | 01100 | 00001 | 00011 | 11000 |
| 110 | 01100 | 11000 | 01100 | 00001 | 00011 | 11001 |
| 111 | 01111 | 11110 | 01100 | 00001 | 00011 | 11001 |

One column alone can leave ties. The six choices of waiting zero through five free receipts before the grant, tested on separate copies starting at t in 25 through 36, distinguish all 36 positions. For each comparison the replay checks the sender histories through the cut against the free copy. The table accounts for **864** equal-release interventions.

Keep this reader and table on the [matched copies](README.md#how-much-memory-must-a-predictor-retain). There are 72 starting points with **71 further receipts on the free copy**. At each point six bits also select the correct starting position, and the same table gives all six later answers, **432** comparisons. This checks a change in initial funding and controls for remaining receipt count. The records already existed. No new native trials or independent statistical samples are claimed.

## Two finite minima

* Without extra information, five binary reports can distinguish at most 32 positions. Six suffice here.
* Require one fixed binary function at both senders, with input restricted to a suffix of local signs immediately before the issue. Give the decoder the last six reports and nothing else. Six preceding signs cannot suffice. On the 96 releases with ordinary priority consider all twelve bids and t from 25 through 30. Only nine different six-sign inputs occur at the relevant issues. The reader tests all 512 binary assignments. Each leaves at least one report string with two distinct target positions. It even allows multiple report strings for one position. Any shorter sign suffix is a special case.

These bounds concern this report format. A sender can be influenced by earlier payments from W, and the two senders alternate on this menu. Although the bit calculation ignores W's outgoing doors, the comparison does not remove feedback from the apparatus. The periodic signal is visible in the joint free records. Its identification with a material frequency and its relation to independently measured rest energy remain open.

Run `python3 -IBS payers.py` here.
