# Can a clock distinguish a longer route from a missing reply?

Test level-indexed repair v0.1. The final law remains open. Use the [two reporting stations](EXCHANGE.md) at 0 and W on fresh complete Levels 2, 3 and 4. Set t to twice four to the level and W to 2t+3. Use seed 1477, placement one and both receiver priorities. The web of contacts and the two reporting addresses stay fixed. Only the order in which the books accept a group changes between priorities.

## 1 · A shortage on each approach

Start with four units per working station, six at 0. Read the following lists from the receiver outwards.

    7, 2, 25, 12, 15, 10, 27, 30, 29, 18
    D, 4t, 4t+7, 4t+2, 4t+25, 4t+12, 4t+15, 4t+10, 4t+27, 4t+30

D is 2t+1. Give each odd station in the lists one unit. Set the hand at each listed station to skip its predecessor on a short payment, taking 0 as the predecessor of 7 and D. On each approach independently choose no loss or remove one opening unit at position six, eight or ten counted from one. The [reverse order](VACANCY.md) predicts that 7 or D misses 0 on intake 3, 4 or 5 respectively. No intervention follows. Test the full four by four panel in both enumerations to settlement.

## 2a · A clock and a receiving direction

0 hears from V = t+1 each intake. Count V returns through intake six. W should hear 0's latest mark along 0 to 7 to 4 to W, or 0 to D to 2t+6 to W. Likewise 0 can hear W along either reverse route. Each interior station should still pay on the route going out from 0. Compare 0's and W's books only after making the following calls.

For W intake j predict 0's end credit at intake j−2, zero if j ≤ 2. At 0 expect W mark 3(i−1) at the end of intake i. If both approaches miss on i, predict the previous mark instead, then resume the usual sequence. Of the two approaches present, expect the first in local priority to carry the new mark first. When only one pays, expect that one. V alone should bring no new mark when both miss.

## 2b · Return and calibration

Start at 0's first complete intake. Price the first report which, according to W's own book, has heard at least that credit. The call is **three V returns** except for simultaneous loss on intake four, when it is four. Test the second start in the same way, moving the exceptional coincidence to intake five. Use no external timestamp. A return here includes local processing and waiting.

Independently count [alternating reports](EXCHANGE.md) by the end of each intake at 0. Predict 0, 1, 1, 1, 2, 2. Only a coincidence at intake five should defer the second report to intake six. Thus the loss that delays the first measured return need not change the alternating count.

Check 0's reference through V and 3t, and W's through 2t+24. Look for actual repeated full exchanges, including the opportunity to compare the two periods before any omission arrives. Separate the common period that requires repeatable responses from the observed return counts. Test the scope of any finite Level 202 extrapolation by address and causal reach.
