# Can separate payers measure one elapsed time?

**At observer 408 two counters rank the same pair of intervals in opposite orders.** An interval in one preparation gives more ticks from 387 and fewer from 397 than the interval in the other. The counter from 415 marks both stops. Even within an ordinary opening the best constant rates miss by several ticks. We can put a sharp lower bound on that error without choosing a metric.

This result uses level-indexed repair v0.1. The final law remains open. [Predictions before settlement](RATES.md) · [A count that does transfer](OUTLETS.md) · [Local reader](read.py)

[Three separate groups](TIME.md) recover when later payments will meet. The order of their exchanges supplies timing information lost in the totals.

## 2a · Let the elapsed times be unknown

408 starts just after its first receipt and stops on receipt number 859 from 415. These ordinals were fixed by a separate reference. Here are the readings at Level 3, placement one, seed 46021 with the ordinary priority. Only grants three and four working contacts away change. The two arms have the same total funding.

| Opening | From 387 | From 397 | From 415 | Stop on local credit |
|---|---:|---:|---:|---:|
| Minus | 815 | 862 | 859 | 2,537 |
| Reference | 821 | 856 | 859 | 2,537 |
| Plus | 827 | 850 | 859 | 2,537 |

Even a nonlinear strictly increasing conversion of each of the first two counts to a duration fails. One ranks plus longer, the other ranks minus longer. This tests a fixed conversion of the **interval count alone**. A phase, order information, a changing rate or another instrument could change the answer.

Take positive fixed rates \(r_A,r_B\) and a possible fixed offset per counter. Allow any durations \(T_+,T_-\). If \(T_+\ge T_-\), the second count falls by 12 where its expected change is nonnegative. At least one of its errors has magnitude at least six. If \(T_+\le T_-\), use the first count instead. This argument needs no synchronization across runs.

The two contrasts each passed the signed prediction under both priorities and on both seeds 46021 and 47017. All eight differences survived the stop on the unchanged payer's ticket as well as the stop on the reference credit count. Each payer's own paid door totals independently check the receiving counts over its full book. The two priorities use the same starting directions.

## 2a · An exact error bound inside one book

Could we recalibrate for each opening? Take every interval bounded by two receipts from a third payer. Let \(A,B\) count the other two payers inside it. Give the clock hypothesis separate positive rates and let the elapsed time between successive marks be any nonnegative number. Require additive durations and at most \(e\) ticks of error on each **interval count** in its own units. The clocks can have arbitrary origins.

Put \(t=r_B/(r_A+r_B)\). Subtracting the two scaled readings cancels duration, so

\[
  |B-t(A+B)| \le e.
\]

Conversely, if every interval passes this bound at one \(0<t<1\), assign the time increment \(A+B\) between adjacent marks and rates \(1-t,t\). Both errors meet the bound on every interval by additivity of the counts. This constructs a compatible time for this comparison only. The construction permits ties between marks. Requiring strictly positive time between marks can only strengthen the lower bound.

Use cumulative counts \(N=A+B,Y=B\) through each mark. The largest absolute interval residual is the range of \(Y-tN\). The [solver](conversion.py) minimizes this range exactly. Each ordered pair of marks gives an affine lower bound on the range. Intersect one decreasing and one increasing bound. If their intersection attains the range there, both bounds together prove optimality. Otherwise replace the bound having the same slope sign as the worst residual there. The minimum of the two-line envelope increases strictly. There are finitely many pairs. A positive worst residual always has nonzero slope because zero change in N implies zero change in Y. For a perfect fit any nonconstant interval and its reverse certify zero error. We require both clocks to tick between the first and last mark.

**Check with two intervals.** Use ordinary stock four, seed 42049, reversed priority. Count A from 387 and B from 415. From ticket 1 to 122 of 397 the counts are 121 and 121. From 122 to 321 they are 191 and 206. Thus any admissible error is at least

\[
 \max(242t-121,\ 206-397t) \ge 605/213.
\]

At \(t=109/213\) the entire book attains this bound. This one witness already excludes even two ticks of interval error, the allowance for two endpoints each uncertain by one tick.

| Openings at 408 | Choices of book and marker | Smallest required error | Largest required error |
|---|---:|---:|---:|
| Four ordinary seeds, two priorities | 24 | 605/213 | 4340/1149 |
| Two new seeds, two priorities, seven grant settings | 84 | 250/151 | 20345/1593 |

This second analysis uses the same books after acquisition. Each comparison fits its own rates to all the readings, giving the clock hypothesis every advantage. The choices overlap. The numbers are deterministic bounds for these readings.

## 1 · Why the distant changes give exact counts

Fix the opening hands, contacts and priorities. Every working register starts with at least one unit, retains one, and has exactly one at settlement. Write \(h\) for any signed integer function on working registers, zero at collection. Change the initial stock at u by
\[
 d(u)=3h(u)-\sum_{v\sim u}h(v)
\]
where the sum uses working neighbours. Require each working site to pay at least once in each settlement. Starting with at least two everywhere suffices. Then the change in the **total paid on each of u's three doors** is exactly \(h(u)\), including on a collector door.

Here is a proof that also handles negative entries. Write \(x_u,y_u\) for the actual issue totals in the first and second settlements. Let \(D_u=y_u-x_u-3h(u)\). Subtract the balances. After subtracting \(h(u)\) payments on each door, the outgoing differences at u are the signed counts of a consecutive cyclic word of length \(|D_u|\), with the sign of \(D_u\). This follows by extending the three-door word periodically in both directions. The incoming signed counts at each working u sum to \(D_u\).

At the sites with \(D_u>0\), the total incoming difference equals their entire positive output. Thus no positive output can leave that set, even to collection. Each of these words ends on the second settlement's last paid door. In the openings here every site pays, since all start with at least four. That last door leads to another site whose last issue is later, since a working receiver must spend the incoming unit before it settles. A nonempty finite closed set is impossible. Interchanging the settlements excludes negative D as well.

No comparison of service times enters the measured clock.

## 2b · Which linear clocks remain possible?

The [three choices of h](grants.py) vanish near collection, so summing d gives zero. At 408 and through two contacts d vanishes as well. The reference puts four units at each of the 2,550 working registers plus a reserve of 624 spread over 21 sites outside the protected region. Each arm has 10,824 units. The changes from the reference at 408, in the order 387, 397, 415, are

\[
 \pm6(1,-1,0),\quad \pm6(0,1,-1),\quad \pm6(1,1,1).
\]

Take the interval from the first receipt, excluded, to the predicted final local credit, included. The first receipt is unchanged within each matched comparison. The first two shifts keep the end credit fixed. They force any linear combination invariant under both to weight all payers equally. The third shifts the end credit by 18 and supplies the last independent direction. Suppose two affine functions of the three counts give the same duration after fixed positive rate conversion. Their scaled difference must vanish in these three independent directions. Hence their coefficient vectors must be proportional, with compatible offsets. Agreement of two such instruments gives only one linear reading. This rank argument uses three different comparisons and does not assume equal durations across them.

The stop credit is a local ticket predicted using the reference. Silence never tells 408 when settlement has occurred. The theorem covers whole issue totals. Survival of the opposite shifts at the third payer's ticket is an additional measurement. The error bound inside a single book needs neither the terminal credit nor a reference run.

## 1 and 2a · Can an extra unit be invisible outside its source?

At 275 the cyclic order is 284, collector, 524. Compare stock four starting at 524 with stock five starting at the collector. Keep all other grants at four. This separate control changes the total funding.

Until the first visit spending fewer than three units in the smaller opening, both pay all three doors at each visit. The extra unit and the one-door difference persist. At the first shorter visit, including a possible empty one, the larger opening pays the collector first and then precisely the same working doors. The two hands and holdings now coincide. One may extend a quiet settlement by empty visits for this argument. Throughout, the [receiver rule](../../../../../../service.c) transmits the same labels to the same working neighbours in the same receiver order. 275 is outside the special direct pair that reports first doors. Thus no other working book can tell these preparations apart, even after settlement.

The [replay](vary.py) compares all 2,549 other books byte for byte. All four comparisons tie. Moving only the hand changes 2,546 or 2,547 other books. Adding only the unit changes 2,541 or 2,545. The opening hand or 275's own debit to collection would distinguish the pair. An exterior inference of the extra grant without this information fails, even with unlimited counting precision. See also the [earlier hidden grant](../../../../../outlet_bounds/README.md).

These controls constrain what an instrument can infer about funding. Equating a unit with mass, charge or a particle would need independent measurements. This study leaves proper time and rest energy open.

## Replay

From this directory run `python -IBS read.py` to check both archived comparisons. Run `python -IB vary.py` with NumPy and a C compiler to repeat the complete settlements, including reversed traversal, test the door theorem everywhere and compare the original archive. The reader pins both compressed archives by SHA-256. The acquisitions also retain the native fingerprints.
