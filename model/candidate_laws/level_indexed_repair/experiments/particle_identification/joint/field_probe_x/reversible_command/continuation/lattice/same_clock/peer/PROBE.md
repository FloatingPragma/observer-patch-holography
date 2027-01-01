# How many grants does W need to read both answers?

**2a and 2b · Fixed inquiries after a [14-receipt command](../../README.md).** With N and W registered, ten additional grants suffice to distinguish all nine answers at W using only delivered N credits. The grants restore the four workers’ holdings and ready doors. They advance the clocks and leave new entries in the books. The reading is a test of this supplied apparatus.

## How to read the marks

Give PNNWWPNNWP in that order, clearing each grant. The inquiry costs five more receipts at N. W receives three payments from N. Count N credits relative to the inquiry start, first at lifetime credit 16 and increasing by 19 thereafter. The [reader](probe.py) uses only offsets 1 to 4 as labels.

| Interior marks | (A,B) | Interior marks | (A,B) | Interior marks | (A,B) |
|---|---|---|---|---|---|
| 1,3 | (0,0) | 2,3 | (1,0) | 1,2 | (2,0) |
| 1,3,4 | (0,1) | 2,4 | (1,1) | 3,4 | (2,1) |
| 2,3,4 | (0,2) | 1,4 | (1,2) | 1,2,4 | (2,2) |

W reports at the first unambiguous prefix. A first interior mark of 3 already identifies (2,1). After 1,2 or 1,3 or 2,3 the next delivered mark must settle whether 4 occurs. In all three cases without a 4, a payment carrying 5 actually arrives. It closes the list. W never treats silence as a reading.

The [two histories](answers.py) WZ then NP and WP then NZ at the commissioned start originally gave W the same record. At the first inquiry their replies are (1,2) and (1,0). W receives 1,4 versus 2,3 in the interior. Grouping the identical grant amounts as NNNNWWWPPP instead leaves both at 1,3 and distinguishes only five replies overall.

## What makes ten minimal

Restrict to one fixed sequence of serial grants that restores every one of the nine allowed starting settings. Read the marks of the inquiry alone. Write m for its length and n for the number of N grants. Restoring the doors requires whole turns. Each leaf turn pays N once and two buyers once each. Exactly m grants reach buyers, so N receives m/2 and must complete K = (n + m/2)/3 turns. Each leaf receives K from N. Adding its own grants must give a multiple of three.

The checker enumerates each ordering satisfying these necessary counts and verifies actual return on all nine starts. No positive length below six qualifies. Odd lengths cannot qualify. The table gives the largest number of distinct replies any single word at that length can separate.

| Length | Restoring words | All W entries with supplied cuts | All inquiry marks | Interior marks | All inquiry marks and known A |
|---|---:|---:|---:|---:|---:|
| 6 | 211 | 9 | 5 | 5 | 7 |
| 8 | 2,688 | 9 | 8 | 7 | 8 |
| 10 | 34,290 | 9 | 9 | 9 | 9 |

For example NNPPNNNP ties (2,0) and (2,2) at 0,2,4 even when the endpoints are included. Eight length-ten words distinguish all nine from the interior. If W is given the inquiry boundaries and uses its issue doors as well, NZNWNP already works in six grants. The lower bound for marks alone does not cover adaptive grants or extra information from preceding commands.

Run `python3 -IBS probe.py` here for the exact counts, restoration and decoding checks. Each reading has a classical account by the order of the payments. No phase or elapsed-time inference is required.
