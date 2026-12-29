# Two stocked emitters and one timed receiver · OW-01, OW-12

Observer 5 identifies the prepared three-valued difference from two arriving payments in **96 of 96** scans with one issue per emitter per clock interval. Six source preparations with zero difference then reproduce its complete dated journal for either sign, by moving the same paid issues between intervals. This tests which part of the measurement depends on the drive that releases the signals. [Plan](PLAN.md) · [Native records](receipts.json.gz)

### Prepare a localized difference (1)

Use the same three complete Level 0 collector placements and the same [remotely calibrated three-valued meter](../README.md). Emitter A = 0 pays doors to 3, 11 and 5. Emitter B = 8 pays doors to 5, 25 and 7. Give each emitter zero, one, two or three funded turns. Directly deposit one unit at every neighbour its turns have yet to pay. Every arm costs six grants and ends with identical stocks everywhere, including three units at 5. Each source keeps one resident throughout the completed preparation. All other ready doors retain their opening sides. The detector uses the zero-turn, direct-fill comparison on collector 19 as its one timing standard.

In the calibrated meter a full set of three doors returns to its starting value. Every paid A turn changes its door reading by −1 modulo three. Every B turn changes its door reading by +1. Relative to the direct fills the entire difference $d=k_B-k_A$ therefore resides in these two doors. The funding amounts and final stocks match. Which workers received the preparatory grants can differ. The original source is reidentifiable from its earlier paid turns. Neither setting erases those books.

### Read it from real clock marks (2a and 2b)

Keep 5 parked during the scan. Its third neighbour, worker 16, opens and closes three consecutive intervals with four actual payments to 5. Each mark costs 16 three issues. Give A and B three new grants apiece. Under the regular protocol each issues once per interval. Each therefore pays 5 exactly once, after a number of local marks determined by its ready door. In a second trial reverse the order of A and B inside every interval. All payments have matching entries at their working neighbours.

Number the intervals 0, 1 and 2. On the zero-turn standard A and B arrive in intervals 2 and 0. Observer 5 now subtracts this standard from the difference of the two arrival intervals, modulo three. It uses only the three payer identities and the order of receipts. Increasing either emitter’s preparation by one turn moves its payment one interval earlier around the three intervals. This gives the following held readings at all three placements.

| Preparation turns at A / B | A / B arrival intervals | Calibrated difference |
|---|---|---:|
| 0 / 1 | 2 / 2 | +1 |
| 1 / 1 | 1 / 2 | 0 |
| 2 / 1 | 0 / 2 | −1 |

The complete 4 × 4 menu, both orders and three placements give 96 scans, including the timing standard. Six shutter trials leave one emitter funded and shut its outgoing payments. With only one emitter heard the relative reading is undefined. Every ordinary scan ends with eight tasks 5 can pay without a new grant, compared with two immediately before the clock starts. All holdings still match across regular arms at scan closure. Both emitters return to their respective prepared ready doors. Only the emitters have different ready doors across those arms. [Paid assays and blind reader](read.py)

### What a zero-difference source can send

Prepare both emitters with one turn, so $d=0$. Let B issue once per interval as before. Group all three of A's funded issues in interval 2. This yields the identical dated journal at 5 as the ordinary +1 preparation. Group them in interval 0 and the journal matches the −1 preparation. Each comparison begins from the same settled opening and includes 5's preparatory entries, admitted funding, payer identities, payloads, directed contact ordinals and all receipt dates. The final price and free-task challenges at 5 match as well. The six comparisons cover both signs on all three placements. A's own earlier history distinguishes the sources.

On collector 19, the positive scan and its zero-difference control put the A payment on 5’s credit **103**. The negative scan and its control put it on **101**. B pays on credit **104** and the final clock mark arrives at **105** in all four. Thus a single nearby observer can read the three-valued difference under a specified source drive. Its records alone cannot decide whether the emitter began in the signed preparation or whether the drive retimed a preparation with zero difference. No electric unit or sign-dependent transfer to an independently isolatable product follows from this pickup.

Run `python3 -IBS read.py` for the independent check and `python -IB acquire.py` in the reference environment for native reacquisition.

A follow-up removed the pilot and released all workers. On two placements a one-door difference at 8 reappears only at 5. A third placement leaves it at 8. [Free clearance and the no-equal-halves proof](release/README.md)
