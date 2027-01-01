# H's report number predicts D's purchase price

**2a and 2b · Retrospective comparison on level-indexed repair v0.1.** H learns a report from Y at the same count on two releases. The number carried by that report predicts how many fewer fresh grants D needs to buy 360 payments. The comparison uses the [existing source releases](../../README.md), with Y and H registered as passive readers on two bounded Level 202 placements.

H counts receipts from P. D counts its own completed triples, including their intakes. The [payment replay](../../verify.py) checks the correspondence of counts for this saturated preparation. At each cut 44 through 48 a disposable copy measures D's cost with its payees frozen. Here are two pairs from opening `00` with P 662994, H 662999 and D 663006. Early grants arrive just after F's 22nd P receipt.

| Early grants, left versus right | New report at H | Y receipt numbers carried | D's bills at that cut |
|---|---:|---:|---:|
| Six to F versus two to Y | 47 | 36 versus 34 | 91 versus 93 |
| Eight to F versus none | 46 | 36 versus 33 | 90 versus 93 |

On **64 matched pairs** the new report dates agree throughout H counts 41–56. Retain just the difference in Y numbers at 41. It predicts the opposite bill difference at all five later cuts, **320 of 320 comparisons**. With the numbers hidden, equal dates and equal successive changes in the bills leave the price difference unresolved. The [phase balance](../../../../COUNTS.md) gives the first pair the very same six units of advance and the second a difference of one full cycle.

## An absolute prediction at a new report

At a new report on count $q$, call the Y receipt number $m$. Use the cumulative arrivals $E(q)$ at D's other two doors from the single `00free` reference at that placement. These counts repeat across all releases. The forecast uses neither the grant choice nor the tested bill.

$$
B_D(q)=40+3q-E(q)-m-c.
$$

D starts with 321 units, keeps one, pays three per turn and then buys 360 issues on the copy. The correction $c$ comes from F's measured cyclic payment order, starting at door zero.

* At P 662994 the order is Y, D, P and $c=1$.
* At P 1728332 the order is D, Y, P and $c=2$.

To check the implication, on each new report at cuts 44–48 the replay verifies that F has paid Y $m$ times through turn $q-2$, including that turn. F makes two, three and two payments on turns $q-2,q-1,q$. In the first order, the pair at $q-2$ is P,Y or Y,D. D then has $m-1$ or $m$ receipts from F and gets two or one more in the next five payments respectively. In the second order the pair is D,Y or Y,P. D has $m$ receipts in both cases and gets two more. Thus D has received $m+c$ from F by the cut.

All **320 new reports in 256 releases** predict the measured price. Reusing the last number without checking freshness misses **880 of 960** other cuts. The paired and absolute checks overlap. They use the same books and establish a relation between cumulative receipts and a real purchase on the specified copies. The [driven frequency comparison](../yield_per_report/README.md) still fails. No duration per turn, energy per grant or live delivery of H's forecast to D is assumed.

Run `python3 -IBS check.py` here. The [reader](check.py) verifies the [archive](../../books.json.gz) digest, compares reports and bids and replays every payment and purchase.

## How to read the price between reports

**One earlier answer from P suffices.** Keep the latest fresh Y report, with date t and number m at H. Let k = q − t count further receipts from P. Set b to one if P received a payment from F on the intake two ordinary turns before that report, zero otherwise. In the price formula above use that retained m and replace c by the following entry.

| P | k = 0 | k = 1 | k = 2 | k = 3 |
|---|---:|---:|---:|---:|
| 662994 | 1 | 2 | 3−b | 4−b |
| 1728332 | 2 | 2+b | 3 | 4 |

The bit distinguishes the two possible pairs of F issues at t−2. Starting from the fresh correction, F pays D on each of the following three turns except where its rotating door skips D. In order Y,D,P the three extra deposits are 1, 1−b, 1. In order D,Y,P they are b, 1−b, 1. These are finite counts for this preparation.

[All 1,280 bills](between.py) agree. Reversing b misses 480. H's full payment history and Y register through receipt q are insufficient alone. On the first placement **48 of 175** different prefixes admit two prices. On the second, **23 of 175** do. At q = 44 with P 662994, openings 01 and 02 with eight early units at F agree at H while D needs 87 and 86. P answers yes and no respectively.

Run `python3 -IBS between.py` after the replay. The [test on extra issues](transfer/README.md) finds where this correction breaks and shows how to forecast new reports and bills together from one earlier comparison.
