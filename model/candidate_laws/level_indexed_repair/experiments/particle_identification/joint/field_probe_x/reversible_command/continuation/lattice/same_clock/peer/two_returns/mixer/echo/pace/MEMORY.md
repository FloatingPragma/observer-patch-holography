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

Run `python3 -IBS gap.py` for the 16 releases and `python3 -IBS read.py` for the other 24. Across both banks the date checks cover **640,203 matched payments**. The FS calibration also dates all 1,536 Y receipts in the new windows correctly. These are counts on overlapping records. The phase choices are feasibility witnesses. Neither a particular value of the flight nor a unique clock follows from the count.
