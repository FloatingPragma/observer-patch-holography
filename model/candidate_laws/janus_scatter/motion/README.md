# Can two disjoint groups predict where a pair will meet?

**Janus Scatter · 80 homes.** Two negative signs arrive together on contacts 1 and 2 at home 0. Eleven exchanges later home 4 records two negative signs on its own contacts 1 and 2. Sending the signs separately produces just one of these arrivals. Fixing the rotation also loses the other one.

This [selected preparation](PLAN.md) is a test of a moving pattern. It uses the decoded signs of fresh contacts. The [regular chart](REGULAR.md) gives a different answer to a different question. There a group of six can move indefinitely and no smaller finite group can. The 80-home chart has pentagons and the contacts close. No settlement here tests indefinite motion. Janus is the reference. The final law remains open.

[Sign operation](../RETURNS.md) · [Reader](trial.py) · [Alternatives](chart.py) · [Complete release digests and scores](results.json) · [Checks](test_chart.py)

## 1 · What is prepared

Use the [ordinary service](../law.py) with the second pulse of every opening page positive except the two addressed to home 0 from homes 3 and 8. The first pulse changes with the second to preserve the verdict. The two negatives enter home 0 on slots 1 and 2 at receipt 1. When both enter, the majority is negative, so they leave on slots 0 and 1. Separately they would have used 2 and 0. Thereafter the two travel around adjacent circuits of lengths five and six. This gives the following local readings, in the form (receiving home, incoming slot). The two columns sort by address. No name travels with a negative sign.

| Receipt | First address | Second address |
| ---: | --- | --- |
| 1 | (0,1) | (0,2) |
| 2 | (3,2) | (4,2) |
| 3 | (1,1) | (12,2) |
| 4 | (6,0) | (16,2) |
| 5 | (7,1) | (8,2) |
| 6 | (0,2) | (4,1) |
| 7 | (0,0) | (4,2) |
| 8 | (3,2) | (12,2) |
| 9 | (1,1) | (16,2) |
| 10 | (6,0) | (8,2) |
| 11 | (0,2) | (7,1) |
| 12 | (4,1) | (4,2) |

## 2a · What reaches home 4?

Home 4 checks the word sent by each neighbour at its last active entry. On each it reads only the sign addressed to 4, using the [three-sign product](../CAPACITY.md). There is no negative sign on slot 0. Launching slot 1 alone at the initial meeting sends a negative to home 3 at the end. Launching slot 2 alone sends one to slot 2 of home 4. Launching both still sends one to slot 2, and now one to slot 1 of home 4 instead of home 3. Empty openings send none. Under the fixed turn the two individual predictions simply combine.

Run the same comparison on all 60 oriented images. Also prepare each pair along the first eleven receipts as a new first arrival on each image. These give 660 distinct paired preparations and 180 deletion cases including repetitions. The original, [Routed](../repair/README.md) and fixed services each settle all 840. The original and Routed give identical addressed signs throughout, despite different directional answers. The arrival calculation agrees on every entry with the full book for each rule.

## 2b · Who can tell what will arrive?

The [two groups](../panels.py) of 40 homes have disjoint membership. For a common initial segment of receipts each home reports only whether the product of its three incoming signs is positive or negative. In particular neither meeting in the table gives a negative product. No opening copies, individual pulse signs, future receipts or route labels enter the forecast. Compare the readings with every initial array containing zero, one or two negatives. There are $1+240+\binom{240}{2}=28,921$ choices. Allow the same initial array under both rotation rules when the rule is withheld.

With the rule given, each group identifies the initial positions and predicts the entire final list uniquely in **all 660** paired cases, even from the first five receipts. All 180 deletion cases also give unique predictions.

There is an exact reason. In a follow-up check, group the 28,921 alternatives by their first four product readings across the group. For either group under either known rule there are 28,885 singletons and 18 classes of size two. With five receipts there are 28,921 singletons. So five is the shortest sufficient prefix for these groups and preparations. This result is an enumeration over the sign operation. The releases sample only the specified preparations.

With the rule withheld, both groups can still get the future right while remaining unsure what happened at the start. The table counts only cases where **each group separately** has a unique answer among both rules. Every such forecast matches the actual record.

| Receipts | Generating turn | Both identify initial array | Both identify turn | Both predict final array |
| ---: | --- | ---: | ---: | ---: |
| 5 | Majority | 552 | 84 | 192 |
| 5 | Fixed | 564 | 96 | 192 |
| 8 | Majority | 552 | 264 | 372 |
| 8 | Fixed | 564 | 276 | 372 |
| 11 | Majority | 552 | 444 | 552 |
| 11 | Fixed | 564 | 456 | 552 |

Each denominator is 660. For each of the 60 initial meetings both groups predict the final array from five receipts and **neither can identify the initial pair or the rule**. For example, rotate the initial pair at home 0 from slots 1 and 2 to slots 0 and 2 under the fixed rule. Both pairs give a positive product and leave on slots 0 and 1. Until the last receipt there is no further collision. Even pooling all 80 products at every receipt cannot separate these explanations. In the deletion cases both groups always identify the preparation and predict the final array. The rules agree.

## One comparison that removes the rule ambiguity

Use a separate known launch together into home 6, booking 44320070. At receipt 2, home 24 in group A has a negative product for the fixed turn only. Home 7 in group B has a negative product for the majority turn only. The [check](test_chart.py) reads these bits directly. This calibration was selected after examining the contact chart. It is an intervention with a known preparation.

If the same turn applies on a new run, each group can now use its own five-receipt inverse. The argument applies even to openings omitted from the releases, within the bound of two negatives. Neither bit distinguishes Routed from original Scatter. The two use the same sign operation. More general preparations, changes of rule between runs and other turn mechanisms are outside the comparison.

## Why the test ends here

Formal iteration of the sign permutation takes the displayed meeting around the five homes $0,4,12,16,8$ and returns after 55 exchanges. The 60 copies are twelve cycles with five choices of meeting. Enumerating all 28,680 unordered pairs gives a longest period of 125 and at most 20 different receiving homes per orbit. This iteration is useful for selecting controls. A sphere in this experiment stops after receipt 12. New launches at different phases do not extend any observer's book.

The measured motion concerns a joint contact pattern and its effect on a later arrival. Eleven exchanges are an order separation. These data do not establish proper time, an independent distance, a persistent species in three dimensions or a rest energy.

## Replay

Set `KERNEL` as in the [replay guide](../README.md#replay). From the repository root run

~~~sh
python -m model.candidate_laws.janus_scatter.motion.trial "$KERNEL"
python -m pytest -q model/candidate_laws/janus_scatter/motion
~~~

Compare parsed JSON. Each digest covers the bookings in [schedule order](PLAN.md). The full books are the Collider's newline-delimited records, checked byte for byte against Python with the ready order cycling by seed. The other digests cover opening words in home order and arrival lists in receipt order, each list preceded by its length. Incoming addresses use $3h+k$. The period rows give exchanges, number of receiving homes and number of cycles. Each score array lists all phases together, the first phase alone and the deletion cases, in that order. The original and Routed use the same forecast table.
