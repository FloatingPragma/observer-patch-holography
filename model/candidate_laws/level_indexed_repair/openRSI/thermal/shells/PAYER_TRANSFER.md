# Does knowing the first payer determine the return?

**2a and 2b · OW-03 and OW-27.** No, even if 6118 keeps the first three complete incoming messages. On one preparation the first payer is 5873 on both trials. After twelve further through payments 6118 receives a return from 6369 on only one of the two trials. Counting 6118's own preceding issues predicts both answers. [Two pilots](TWO_PILOTS.md) test the date with other observers' records.

[Original calibration](ONE_MORE.md) · [Frozen predictions](PAYER_TRANSFER_PLAN.md) · [Census](payer_transfer.py) · [Selected pair](TWELVE_PLAN.md) · [Native service](acquire_twelve.py) · [Records](twelve.json.gz) · [Replay](twelve.py)

## A transfer test on the same opening

Use bounded Level 202, seed 1477, placement zero, stock one, after the joint clearance of 8192 units each at 732 and 2124. The original 43-position cycle fits every earlier question. Its input is the first payer and half the through-payment count since the first receipt. Its outputs are the sector relative to credit 70 and answers at three settings of 6369. The reader rebuilds the table from the old records before using it. Keep the two closing payments at a helper, the extra unit at 6118 on the selected receipt and the first-receipt supplement at 6369.

Clear a single unit first. Of 6,426 working origins, 6,373 miss both 6118 and 6369. On fresh copies after each of these clearances, launch one unit from each of the 48 earlier origins other than 6118. All 305,904 trials still reach 6118. There are 60 distinct panels of first payers, stops and through counts. The path with two extra units changes on 26,386 trials and the list of observed stops with payer and counts changes on 4,860.

| Question | Right | Wrong | No entry | Right on changed lists | Clearances with contradictory answers at one payer and count | Earliest such count in pairs |
|---|---:|---:|---:|---:|---:|---:|
| Relative sector | 558140 | 6557 | 4437 | 12371 | 487 | 6 |
| Reply with zero or one extra, each setting | 534209 | 3391 | 5939 | 11783 | 483 | 12 |
| Reply with two extra | 560101 | 4596 | 4437 | 14332 | 486 | 6 |

All errors and abstentions are on changed lists. These are finite counts by the short payment rule, with multiplicities. The clearances and launches have no probability weights. Both of the last two columns test exact count equality **before** reducing modulo 43.

**Why the short rule works.** Follow the one excess unit. At 6369 the cyclic destinations start at 6118, collection, collection. Any first supplement goes straight to collection, leaving exactly one continuing path. With zero or one extra the second arrival at 6369 ends the path. With two it returns once more, then the third arrival ends it. At 6118, beginning at credit 70, the destinations cycle through 5873, 6369, 5877. Consequently at a stop after $k$ previous issues there have been $\lfloor(k+1)/3\rfloor$ previous visits to 6369. Both smaller supplements stop before $k=5$ if the path lasts that long. The census checks the visit count including the single eight-receipt trial. To skip an unchanged walk it suffices that its original path avoids every changed door. Induct on the successive issues.

At the chosen receipt 6118 now sends twice. One of the other recipients gets two additional units and therefore certainly replies on its next turn. A following issue at 6118 closes the intake in which to look for 6369. Its door is used unless $k=2$ modulo three. Only a contact that returns on this visit counts. Thus the relative sector is $k$ modulo three, and the answer is yes for $k=0,1$, also for $k=3,4$ with the two-unit supplement. This inference uses only the selected 6118 count and the specified apparatus. Extending the forecast past this intake is a different problem. See [a second return and a switch at 6122](SECOND_PILOT.md).

## Two trials at count six

Choose clearance 5626 from the census. It takes 132 issues including collection. Compare releases A at 5873 and B at 6114. At each priority the initial journal of 6118 through its first receipt agrees, as do its signed entries and the complete incoming fields through the **third** receipt. The senders are 5873, 5873, 6369. With two extra units at 6369 the paths from the first receipt to the selected stops are

* **A** follows 6118 → 5873 → 5632 → 5873 → 6114 → 5873 → 6118 → 6369 → 6118 → 5877 → 5636 → 5877 → 6118.
* **B** follows 6118 → 5873 → 5632 → 5873 → 6114 → 5869 → 6114 → 6365 → 6114 → 5873 → 6118 → 6369 → 6118.

The same prefixes hold with smaller supplements. On its fourth receipt A has credit 73 and relative sector 0. On its third B has credit 72 and relative sector 2. With supplements 0, 1, 2 the answers are **no, no, yes** versus **no, no, no**. The cycle forecasts sector 2 and three negative answers. Both the door history and the externally chosen stop can distinguish the trials. Once the launches are known, 6114 already distinguishes issuing first on B from receiving first on A.

Eleven local reply tests and twelve release trials per priority and traversal give 92 native runs. All four echo centres give all three replies with full and minimum grants. Each available withholding control loses one. Reversing priority reverses intake order. These are observations of grouping.

**Clock implication.** If those groups have a common date, directed costs transfer including handling and the round trips share one positive duration $R$, the selected stops are both at $6R$ after the first receipt. Any common free evolution reset solely by the same first records then presents the same clock to a fixed detector. It cannot give opposite certain answers. Even a probabilistic readout with identical input must err at least half the time on a balanced choice of these two cases. The local issue count escapes this exclusion. With arbitrary fixed positive directed costs the first gap on B is still strictly longer by the two excursions at 6114. The second gap is the same on both. Equal round trips predict first fractions $3/4$ and $5/6$. Handling dependent on previous calls can change even these comparisons.

Run **python3 -IBS payer_transfer.py** and **python3 -IBS twelve.py** here. With model dependencies **python3 -IB acquire_twelve.py** reconstructs the archive and checks both traversals. The native comparison was selected after the short search. No inference from payment order to an elapsed proper time is needed for the observed answers.
