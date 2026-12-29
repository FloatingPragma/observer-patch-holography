# Can observer 0 tell whether two short delays equal one long delay?

The [two-arm detector](README.md) distinguishes three response lengths.
Its order table alone allows unequal spacing. To test addition,
put two independently set delays on each arm of a common release.
Choose paths from the Level 0 contact list before scoring the response.
Use level-indexed repair v0.1. Physical time and the final law are open.

## 1 · One release

Give 10 two spare units and all working stations a resident. It
pays 1 and 15 on the same initial visit. Use the following paths.

| Path | Route | First switch and two side stations | Second switch and two side stations |
|---|---|---|---|
| Left | 10, 1, 2, 13, 14, 11 | 1, 4, 9 | 2, 7, 20 |
| Right | 10, 15, 28, 31, 18, 11 | 15, 12, 23 | 31, 36, 27 |

Each switch goes straight ahead or visits its side station, with
an optional further out-and-back visit. These settings are 0, 1, 2.
Only initial doors change. Aim 11 at 0. Use the ordinary source
bits, including 16 at 14. Repeat with no bits. Settle all 81
settings at seed 1477 with ordinary and reversed receiver priorities.
Also repeat at seed 31091 with ordinary priority. Check the full
scalar run and reversed traversal.

## 2a and 2b · Held comparison

For settings i,j on the left and k,l on the right, predict a tie
exactly when i+j=k+l. Read observer 0's first receipt. A tie gives
credit two from 11. Otherwise credit one carries bit 16 if the left
arrives earlier. Compare against the payers at 11.

Fit only baseline tie 00/00 and ties 10/10, 01/10, 10/01,
20/11, 02/11, 11/20 and 11/02. Orient the unit with 10/00.
Allow a fixed baseline offset and an arbitrary contribution per
switch and nonzero setting. Test every other comparison without
changing that solution. Quantify how finite tie resolution changes
the inference. Check that relaxing additivity can defeat the
interpretation.
