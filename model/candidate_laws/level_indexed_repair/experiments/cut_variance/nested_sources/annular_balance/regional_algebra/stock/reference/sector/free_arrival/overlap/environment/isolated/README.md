# Two marks on the same payment or three receipts apart?

**2a and 2b · OW-26 and OW-27 · bounded Level 202, opening 1520.** Observer 95 makes the same purchase on two separately prepared copies. In one case the marks of 93 and 45 arrive together. In the other, 95 must spend the first marked payment to keep the journey going before the other mark can reach it. This orders the first arrivals even if 95 waits before registering them.

## Isolating the change

At warm clearance fund observer 3 and one of 9 or 4. All 6,281 working observers outside the 145 homes through contact depth 8 have **identical prior payment books**. The observers count issues minus receipts to identify the grants. The whole network makes 681 or 702 payments during this adjustment. The exterior books already fix the net funding inside at clearance. Moving one grant changes placement and the work done, with no independent evidence of a change in total mass.

This pair was selected in the [existing census](../rim/README.md). Among sixteen settings per opening on sixteen openings, 138 pairs agree on the full exterior. Opening 1522 has none. Launching one further unit at each of forty exterior homes gives 5,520 matched comparisons. In 3,136 the entire later books agree. In 1,586 only interior records change. In 798 the exterior records change too. These are paired comparisons with reused trials.

The [exit calculation](EXCHANGE.md) predicts that only 95 among the forty launchers changes the very first outward crossing on this preparation. The same ordinary admission goes from 95 to 66. With 9 funded it exits from 64 to 93. With 4 funded it exits from 26 to 45. Both 45 and 93 are outside the region. This comparison holds the outside preparation fixed. [A change in outside correlations](../flight/SEPARATION.md) could also alter a trip.

## The new detector

Reserve two unused payload bits before warm settlement. At the end of the source adjustment let 45 and 93 each set one. Release one unit at 95. Each payment transfers the accumulated marks. There is no later admission or direction instruction. Each receiver starts its list with the release. These cuts, the two tags and the choice of experiment are supplied.

| Reading | Fund 3 and 9 | Fund 3 and 4 |
|---|---|---|
| First payer at 45 | 66, carrying 93’s mark | 26, no mark |
| First payer at 93 | 64, no mark | 64, carrying 45’s mark |
| First three payers at 95 | 66, 126, 128 | 66, 126, 128 |
| Marks arriving at 95 | 93 on receipts 1–3, both on 4–6 | Both on receipts 1–3 |
| Payer bringing 45’s mark to 95 for the first time | 66 | 66 |

A mark identifies a journey that visited its owner. It supplies no angle.

**A bound even with variable registration waits.** Use the order at 95. Write $A_h$ for the first arrival carrying the mark of $h$ in any account separating arrival from registration. Let $R_i$ be registration of the incoming payment numbered $i$ and $I_4$ the fourth issue, counting the launch as issue 1. On the first arm the single surplus enforces

$$
 A_{93}\preceq R_1\prec R_2\prec R_3\preceq I_4\preceq A_{45}.
$$

The first payment bearing 45’s mark is issued downstream of $I_4$. No other surplus can run ahead while 95 waits. On the second arm $A_{93}=A_{45}$ because both marks first reach 95 on the very same payment. On any increasing clock at 95 that dates these events, the first arm’s arrival gap is at least the interval from $R_1$ to $R_3$. The second arm’s gap is zero. This uses no time comparison between observers or between preparations and no common price per receipt. It leaves propagation and handling mixed together. The marks travel on one unit. Treating them as independent light rays would change the experiment.

## The limits of a longer path

From the launch through the first return with 45’s mark there are 492 directed payments with 9 funded and 90 with 4 funded. Every directed contact in the shorter path occurs at least as often in the longer one. The same containment holds from 45’s first dispatch to that return, with 408 and 78 payments. Under a common positive duration per directed contact, allowed to differ across contacts, both comparisons therefore have a strictly positive difference. The order bound above needs no such assignment.

A common price per *turn* can reverse the path comparison. Count consecutive triples of homes, pricing each internal relay by the incoming and outgoing neighbour. On the full paths cancellation leaves 423 unmatched turns on the longer path and 21 on the shorter. With a common price in $[1,M]$ per triple, no other costs and equal endpoint treatment, the least possible difference is $423-21M$. This is sharp by charging every triple in surplus on the shorter path the maximum price and all others one. On the part starting at 45 the analogous bound is $346-16M$. No inverse-square acceleration, light bending or gravitational delay follows from this order alone.

## Checks

The choices of launch and markers followed inspection of unmarked books. The tagged predictions preceded the new native runs. All 80 tagged trials and six controls match the calculated words. Reversing service or exchanging codes preserves the answer. Silence removes both labels. Dropping the two bits recovers the full earlier payment books in every case.

Run `python3 -IBS read.py` to [predict and check](read.py) the [marked books](marks.json.gz), `python3 -IBS exchange.py` for the [exit theorem](EXCHANGE.md), and `python3 -IB acquire.py` in the model environment to repeat the native trials.
