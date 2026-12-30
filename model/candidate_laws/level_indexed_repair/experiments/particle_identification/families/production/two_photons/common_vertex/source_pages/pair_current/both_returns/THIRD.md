# Which observers can identify every encounter at these two stops?

**33360908 and two ring workers identify all 20 encounters that feed the selected catchers, even with the ink disabled.** This is a result for simultaneous redemption into the prepared guides. It strengthens the production measurement used in OW-08 and OW-01. Neither electric response nor conversion to photons has been identified.

### Three local readings · 2a and 2b

1. Ring workers **33360896** and **32674305** each check their first two entries after preparation. Did they receive twice before making their first payment? Either worker can witness the encounter. Every ring worker starts with at least one resident. Two receipts before any payment bring at least three units together. This preparation has only two surplus grants. Both must therefore have been available to the same worker before its first issue.
2. Side buyer **33360908** checks its **first local receipt** from 33360921 after simultaneous redemption. The two selected catchers are 33363974 and 33360903. With both occupied, the converging guides deliver to the side buyer. With at most one occupied, a sole surplus follows a route that misses it. The complete native double-catcher trials and the frozen single-catcher routes establish the implication. [Route check](read.py)
3. Accept the history when either ring worker reports the two receipts **and** the side buyer reports delivery. Their reports refer to the same prepared history. They can compare signed entries without equating elapsed times. The 33360896 witness covers 19 qualifying encounters. The other worker covers the last one at opening 512, axis 0. A control that pays fresh grants at the catchers gives the same delivery at 33360908 while both source witnesses stay silent.

| Reports per receipt priority | Observed |
|---|---:|
| Source exposures (729 opening choices × 3 source axes × 3 admission schedules) | 6,561 |
| Meetings anywhere on the ring | 210 |
| Meetings witnessed by either ring worker | 63 |
| Meetings also delivering to both selected catchers | 20 of the 63 |
| These meetings identified by the three observers | 20 of 20 |
| Reports among other meetings / exposures without a meeting | 0 of 190 / 0 of 6,351 |

The same table holds for both ring receipt priorities. Every one of the 102 opening/axis combinations occupying both catchers and 14 representatives of other catcher pairs underwent simultaneous redemption at both physical collar widths. For each width, we reran the 696 preparations (116 opening/axis combinations × three admission schedules × two priorities) with all source and catcher marks disabled. At every active site the source, driven and final books returned the same ordered incoming and outgoing tickets after dropping the original colour bits. Every retained page was empty. The complete source archive covers the other openings and the single-route implication above excludes a positive side reading there. The reconstruction uses no supplied label to distinguish the two products. The finite menu, guide preparation, choice of witnesses and simultaneous redemption are part of this result. The rule was found by examining that menu. The two widths replay those same preparations. [Reader and physical control](third.py)

### Why the two remote buyers top out at ten

The two buyers **33360908** and **33358352** can compare their complete signed books and their retained pages at their first receipts. For ten true encounters those reports identify the two different feeders at their second receipts. The other ten give a different, ambiguous pair of reports.

| Source history | 33360908's book and page | 33358352's book and page |
|---|---|---|
| Opening 17, axis 2, jointly admitted, genuine meeting | `3b`, 33363969 at receipt 1 | `3d`, 33360896 at receipt 2 |
| Opening 8, axis 2, right admitted and settled before left, no meeting | `3b`, 33363969 at receipt 1 | `3d`, 33360896 at receipt 2 |

The ten ambiguous encounters all give the second report pattern. Any rule that accepts it accepts the successive-source control as well. Ten of twenty is therefore the exact maximum for a classifier using only these two buyers' first-receipt books and pages with zero false reports. Adding the first two entries of feeder 33360896 lets the **two buyers plus that feeder** separate all twenty. Accept the two second-dated pages immediately. For the ambiguous pair of pages accept only if the feeder received twice before its first issue. The mark-free three-observer test above uses a different panel.

Run `python3 -IBS third.py` to verify the counts, collision, route checks and fresh-grant control. Run `python -IB third.py --without-ink 8` and `python -IB third.py --without-ink 10` in the law's NumPy environment for the physical control.
