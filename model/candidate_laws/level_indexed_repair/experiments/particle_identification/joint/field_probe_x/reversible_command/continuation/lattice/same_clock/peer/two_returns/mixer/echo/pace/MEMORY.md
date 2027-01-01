# How much must the relay remember to date its payments?

**2a and 2b · Level-indexed repair v0.1.** On the same [two bounded Level 202 placements](../../README.md), two neighbours pay F, which sometimes pays a third neighbour Y. Suppose one incoming stream is steady at F. If a local clock adds a positive duration at each operation, how much of the preceding book does it need?

**Three previous codes suffice. Two can fail on a single release.** This is an exact minimum for a specified class of clocks. It holds even if the clock can inspect the new operation before assigning the gap. A prediction made before seeing that operation has a different limit. The regularity of an incoming stream is a timing premise. The records alone establish the payment orders below. Physical proper time and the final law remain open.

[Plan](PLAN.md#a-late-payment-before-the-next-appointment) · [Records](extra.json.gz) · [Replay](gap.py) · [Date assignments](read.py)

## One more receipt, with unchanged reports at H and Y

Use the [ordinary FS preparation](README.md) with 112 at P after 28. At each of four contacts q, give F one unit after q−1 in one release and after q in the other. The cuts are counted by payments between P and H, with the same count from P at F. Each release runs to settlement. The two enumeration orders agree. On all eight pairs of releases **only F and one buyer change their payment words**. The two registered readers' marks are unchanged. Copies used to price a job are separate interventions.

A code 0, 1 or 2 is an issue to that door. Codes 3, 4 and 5 record incoming payments in priority order. Compare each buyer's local book up to the first difference. The table shows the last four common codes and what comes next.

| Buyer | q | Common ending | Earlier grant | Later grant |
|---|---|---|---|---|
| P 662994 | 95, 111, 127, 135 | 0124 | 5 from F | 0 to F |
| D 1727676 | 95, 127 | 0123 | 4 from F | 0 to 1727653 |
| D 1727676 | 111, 135 | 0123 | 4 from F | 5 from 1727679 |

F has just received from P and D. On the first placement F pays Y and D. The extra unit lets it pay P too. On the second it pays Y and P, adding D if funded earlier. In each buyer's word a single receipt moves forward past a block of otherwise identical operations. The later issue or receipt still happens.

**A prediction limit.** Suppose a buyer assigns a positive gap to its next operation using only its prior local book, with the same rule on both releases. It must assign the same gap from identical prefixes. On the first two rows, the earlier release then reaches the next issue 0 strictly later, measured from the preceding issue 0. Such a timer cannot also keep that interval fixed. On the third row even learning that the next operation is a receipt leaves the two gaps tied. If the span to the next receipt from 1727679 is to transfer from an earlier matched receipt from that same neighbour, the timer needs more information. The neighbour's word is unchanged. The span would transfer if its issue interval and the change in delivery time repeated. No cross-release simultaneity is assumed.

## A lower bound after the operation is known

F receives P then D as 4 then 5 on the first placement and D then P as 4 then 5 on the second. For each of the eight earlier releases the book at F contains all six strings below between the 29th and 157th paired intakes. Start the clock at the first **5** and stop at the second **5**. The preceding 4 is part of the clock's memory.

| First issue | Two issues | Three issues |
|---|---|---|
| 0 | 450145 | 4501245 |
| 1 | 451245 | 4512045 |
| 2 | 452045 | 4520145 |

Let $g(abc)$ be the duration from b to c if the last two codes were a,b. The rule is fixed at F and may use arbitrary positive values. Subtract the short interval from the long one in each row and sum. The two opening gaps cancel within each row. The three endings through 4 and 5 cancel across the rows, since the same three ordered pairs of final issues occur on both sides. The sum is exactly

$$
g(012)+g(120)+g(201)>0.
$$

Thus these intervals cannot all be equal. Steady launches to F and constant travel on that link would make them equal. If the source intervals or travel times vary, their variations must account for the difference. Nothing here compares the rates of different observers.

If every gap is at least $m>0$ and all six intervals are within E of one period, then $6E\ge3m$. The error floor $m/2$ is sharp for this interval test. Charge m for every gap except an issue followed by 4, which costs $2m$. Then two issues take $5m$ between the two 5s and three take $6m$, even if a receipt 3 intervenes just before 4. The common estimate is $11m/2$. This last construction concerns the intervals alone.

## A positive clock on the whole comparison

Give F its last three codes and the newly read one. The following assignments also work with the [other four clocks](README.md) and every matched delivery. Between paired intakes F issues two or three times in cyclic order, followed optionally by a receipt 3 before the next 4. Between the 29th and 157th receipts 4 use the following phases in a period of 100.

* On the first placement use phases 25, 28 for 4, 5. On the second use 22, 25.
* The first issue begins a burst. Count positions i from zero. Let j be the number of cyclic advances from the first door to the door for Y, even if the burst ends before reaching Y. Use phase $50+3(i-j)$ for the issue at position i. Every actual issue to Y has phase 50.
* If 3 appears after the burst it has phase 10 in the next period. Otherwise 4 starts the next period directly.

The clock adds the phase difference, crossing a period boundary at the first receipt after the issues. It can recover the phase of the previous operation from the previous three codes, because the longest burst has length three. It computes the phase of the new operation in the same way after appending the new code. No future operation, service number or knowledge of the moved grant is used. Counting the first 28 receipts 4 selects the test window. The minimum applies to the rule for the gaps inside it. A counter, a separate internal state, a mark or a different clock family can change the memory question.

**Check on travel.** The [joint assignment](README.md#how-much-of-the-period-can-be-travel) puts each flight at 25. For the two limiting assignments of period 2 use the following phases at F. Ties are allowed only at these boundaries.

| Flight | Receipt 3 | Receipt 4 | Receipt 5 | Each issue |
|---:|---:|---:|---:|---:|
| 0 | 0 | 0 | 0 | 1 |
| 1 | 1 | 1 | 1 | 1 |

The same local rule for crossing the boundary applies. Interpolate the normalized gaps and the dates of all other operations with positive weight on the strict assignment. Positivity and the memory limit are preserved. The reply inside a single sender period still requires twice the flight to be less than one period. Thus **every common flight time strictly between zero and half a sender period still fits**, even with the three-code restriction at F.

## Can we dispense with regular launches?

Yes, for a test using only three pairs of intervals. This follow-up selected the comparisons after inspecting the [source records](../../../orbit/source/README.md). Take the second placement of `00home`. Neither sender needs a steady clock. Let P 1728332 and D 1727676 each number its issues to F 1727667. An interval numbered i starts at issue i and ends at issue i+1. Match the receipts at F by sender and ordinal.

The first digit of every string below is the preceding operation, included so a two-code clock can price the first gap. The interval runs **from the second digit through the last**. On the sender's side both intervals in a row have the same string. F sees two different strings.

| Sender | Compare i minus j | At the sender | At F for i | At F for j |
|---|---|---|---|---|
| P | 34 minus 93 | 50123450 | 4520145 | 4512345 |
| D | 106 minus 87 | 12345012 | 3451204 | 245014 |
| D | 85 minus 31 | 12345012 | 24501234 | 145204 |

For example, the first interval on P runs from one issue 0 to the next. At F it runs from receipt 5 to the next 5. Add the three differences at F by counting consecutive triples in each column. Once again only $g(012)+g(120)+g(201)$ survives. The [reader](transfer.py) checks the sender strings, both ends of each payment and the cancellation. A [second calculation](gap.py) finds the same sum using four pairs in the first placement with the earlier grant at 95.

Let A be the sum of the three launch interval differences in the table. For each launch interval let B be the flight time of its second payment minus that of its first. Write C for the sum of the three differences of B. Matching the two ends of each payment requires

$$
A+C=g(012)+g(120)+g(201).
$$

This compares durations in common units. Each local origin cancels separately. Any rule that assigns equal durations to the two matched sender strings in each row gives $A=0$, even with different rules at P and D. If F uses a positive two-code clock, the changes in the flight times then have to sum to a **strictly positive** C. With a minimum gap m the lower bound is $3m$. Constant flight times on each link would give zero. In that case the clock at F needs more history, or at least one pair of identical sender strings must have unequal durations. The records alone do not decide which. The three-code assignment above gives a solution with equal sender intervals and constant flights.

## If a local operation takes at least m, how long can a flight take?

Use the same sender and H rates, Y dates and common flight d as above. Measure durations in sender periods. Put a lower bound m on the gaps between consecutive operations at F, from receipt 4 number 29 through number 157. For the 40 releases taken together the exact region is

$$
0\le m\le 1/8,\qquad d>0,\qquad 2d+6m<1.
$$

Two observations on the first placement with the earlier grant at 95 suffice for necessity. Let L be the time from the kth P arrival at F to the issue that Y dates k. This time is constant across the observed k because the two clocks have the same rate in k and both flights have fixed duration. We never set their origins equal.

| P arrival at F | F from this arrival through the next | Y receipt | Consequence |
|---:|---|---:|---|
| 99 | 451204 | 76 | The issue 0 to Y follows four gaps, so $L\ge4m$. |
| 95 | 4501234 | 72 | Four gaps remain after issue 0, so $1-L\ge4m$. |

At 95 the issue 2 back to P follows the Y issue by two more gaps. P takes that payment before launching 96. Two flights, L and those two gaps must fit strictly inside one period. Combining the inequalities gives the stated region. The proof of necessity does not restrict F's memory.

**Sufficiency.** The two limiting rows above give the endpoints at zero floor, allowing ties. For the top edge use two more assignments. Let s be +1 if P arrives before D at F and −1 otherwise. Write $e=\min(0,s)$. In each row set P's offset to zero. These numbers use the row's period T before division by T.

| T | Flight | D offset | H offset | Y offset | Phase of 3 at F | Local order |
|---:|---:|---:|---:|---:|---:|---|
| 16 | 0 | $2s$ | 1 | $8+2e$ | $2e-2$ | strict |
| 8 | 1 | $s$ | 1 | $6+e$ | $e$ | ties allowed |

At F the phases of 4 and 5 are the two sender offsets in increasing order plus the flight. The phase assigned to the Y issue is Y's offset minus the flight. Use the same rule for all issues as before, with spacing $T/8$ around that phase. A negative phase for 3 dates it just before the period origin. The [checker](read.py) verifies the floor on each gap and the assignments on every delivery. Both rows give $m=1/8$ after normalization. The first is strict locally with zero flight. The second realizes the boundary $2d+6m=1$ with ties.

For any allowed positive m, interpolate the four normalized rows with positive weight on the strict top row. This is possible even along the top edge because the sloping edge is excluded. It preserves the floor, gives positive flight and makes every local gap positive. The earlier construction already covers zero floor. At the largest floor a flight must take **less than one eighth of a period**. The records do not supply that floor. A lower bound from an independent instrument would now give a quantitative bound on travel.

Run `python3 -IBS gap.py` for the 16 releases and `python3 -IBS read.py` for the other 24. Across both banks the date checks cover **640,203 matched payments**. The FS calibration also dates all 1,536 Y receipts in the new windows correctly. These are counts on overlapping records. The phase choices are feasibility witnesses. Neither a particular value of the flight nor a unique clock follows from the count.
