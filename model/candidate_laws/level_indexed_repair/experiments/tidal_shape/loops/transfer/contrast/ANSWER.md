# Two extra payments let 186 compare the intervals at 233

**2a and 2b · level-indexed repair v0.1 · bounded Level 202 · seed 1477.** At its fifth receipt, 233 asks for two units. In the two original moved purchases the response fixes the fourth stop at **three fifths** of the interval from receipt 3 to receipt 5 under repeatable directed delays. Neither of the two component round trips is fixed. With changed funding the same payment route can give a different split. The observations establish the payments. Elapsed time still needs a timing assumption. Proper time and the final law remain open.

## A comparison outside the reader

Use moved A and B on the [q97 preparation](../../../../../openRSI/switch/transit/intake/CLOCK.md) after 18's credit 57, with both receiving priorities of 27. The twelve buyers start with seven units each, then one moves from 46 to 14. Call the version with two more at buyer 0 the **supplemented purchase**. All of these choices precede 233's local request.

An intake closes at its last consecutive receipt. Follow [first-service payments](../../../../../openRSI/switch/transit/intake/dial/EDGE.md), matching by contact and ordinal. Count from the cut at 233. Compare these four matches, each between single receipts.

| Sender | Receiver |
|---|---|
| 186[9] | 233[3] |
| 186[12] | 233[5] |
| 233[4] | 186[11] |
| 233[5] | 186[13] |

Delete **every arrow at 233** from the timing calculation. Use the other matches in the payment past of 233[6]. These are comparisons of several books. They need not all be live reports at 233. Let each directed contact have its own positive delay within a purchase, including handling. Set one round $R$ equal to the sum of the two delays on 0–5, separately in each purchase.

The [reader](answer.py) checks the strict order of the full book and eliminates the loop equations on the remaining arrows. It gives

$$
[9,12]_{186}=NR,\qquad [11,13]_{186}=4R.
$$

Here $N=10$ originally and $N=9$ with the supplement. Both endpoints in the first interval receive from 149. Both in the second receive from 233. A fixed offset for the last payer cancels separately in each interval at 186.

Only two further equalities are needed at 233. Let the two incoming matches in the table have the same delay, and likewise the two outgoing matches. Subtract the equations within each pair. The origins and both prices cancel, giving

$$
[3,5]_{233}=NR,\qquad [4,5]_{233}=4R,\qquad
f=\frac{[3,4]_{233}}{[3,5]_{233}}=1-\frac4N.
$$

The result is $3/5$ or $5/9$. No price has been carried between purchases. The extra response is part of the purchase that the equations describe. The [earlier alternatives](MIDDLE.md) still fit the original unextended books.

## Which requests work?

Place zero, one or two units in total at 233's fourth and fifth receipts. Test every split. On both openings, with and without the supplement and at both priorities, zero and one leave the fraction free even after settlement. Two suffice in all three allocations. The arrows in the past of receipt 5 still leave it free. Those in the past of receipt 6 determine it. This minimum concerns only these two opportunities and this apparatus. The [earlier experiment](../../../../../openRSI/switch/transit/intake/dial/fork/README.md) asked what a grant at receipt **six** could establish.

**Changing the handling.** Permit independent signed sending and receiving adjustments for each observer and intake width, as in the [handling comparison](HANDLING.md). On supplemented B both intervals at 186 and the $5/9$ fraction survive, even when 233 is left out of the calibration. On A and unsupplemented B this extra freedom leaves the fraction undecided. The choice of supplement was exploratory. Of all 78 unordered pairs of additional units among the twelve buyers on B with ordinary priority and two units at 233[5], 43 fix both external spans under directed delays. Only the pair 0, 0 does so under signed adjustments.

**Changing the reader.** The two replies to 186 occur first in their respective services when both units go to receipt 4. With both at receipt 5, the second reply occurs third. And the fourth receipt comes from 280, the fifth from 186. Neither a price independent of service position nor an offset independent of payer follows from the records.

To see the cost of the latter, start from delays of 5,000, so $R=10,000$. Allow 233's reading to shift by a fixed offset whenever the incoming payer is 280. This occurs only at receipt 4. Move its date by either $+4,500$ or $-4,500$, adding the offset on arrival and subtracting it on departure. All delays remain positive. The reader extends each assignment to all intermediate entries with strict order. The alternative fractions differ by $0.9/N$, more than twice the target error 0.04. A deterministic report computed from the same signed words and payment past gives the same answer on both datings.

## A circuit that fixes only the sum

Put both units at receipt 5. On each opening the payment path below returns to 81. Use $j=51$ originally and $j=52$ with the supplement.

    81[49] → 112[36] → 149[19] → 186[12] → 233[5] → 186[13]
           → 145[19] → 186[14] → 149[20] → 112[37] → 81[j]

With directed delays write $r(u,v)$ for a two-way price. Remove the six arrows after 233[5]. The remaining equations in the payment past of 233[6] give $[49,j]_{81}=5R$ and $r(81,112)=r(112,149)=r(186,145)=R$. Restore the six arrows and sum the path. Each of five contacts is used once in each direction. Thus

$$
r(149,186)+r(186,233)=2R.
$$

Even the complete books leave both terms individually free. The equations identify the sum that enters [the earlier timing comparison](MIDDLE.md). This does not identify two ranges. As a sensitivity test give one arrow at a time an independent delay in the full book. Relaxing the first arrow preserves the sum. Relaxing any of the other nine leaves it free.

## A successful payment prediction and a failed timing prediction

The [plan](ANSWER_PLAN.md) reserved 45 answers on B with ordinary priority. Add one unit each at two different buyers among the first ten and one at 71. Give 233 two units at receipt 5. The purchases without this response were known.

**All 45** show the four matches above and the predicted return from 186[13] through 145[19] to 186[14]. The prediction of **four rounds** between 186[11] and 186[13] fails in every case where the external clock comparison determines the interval.

| External comparison at 186 | Two rounds | Three rounds | Four rounds | Undetermined |
|---|---:|---:|---:|---:|
| Directed delays | 4 | 17 | 0 | 24 |
| With signed handling | 0 | 7 | 0 | 38 |

The external comparison fixes $[9,12]$ in 30 cases under directed delays and six with signed handling. It fixes both spans in 21 and zero respectively. Under directed delays the 21 splits are $5/8$ sixteen times, $3/4$ three times, $2/3$ once and $5/7$ once.

**A local tie.** For the additional buyers 5, 31, 71 and 12, 14, 71 the entire post-cut signed prefixes at 233 through 5, 186 through 13 and 145 through 19 agree. The external intervals are $(2,8)$ and $(3,9)$ in rounds, in the order short, total. The fractions $3/4$ and $2/3$ differ by $1/12>2/25$. No single value calculated from those three prefixes reaches the target error on both purchases under these timing premises. Further reports can distinguish the purchases.

Run **python -IBS answer.py** for the [170 signed books](answer.json.gz), an independent replay of the purchases from their cuts, the payment predictions and the exact timing checks. Run **python -IB answer_native.py** with native dependencies for [both traversal orders](answer_native.py). The comparisons share the same preparation and several reuse the same records.
