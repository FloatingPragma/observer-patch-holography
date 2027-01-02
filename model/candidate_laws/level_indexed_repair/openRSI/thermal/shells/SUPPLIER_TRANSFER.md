# What an earlier calibration predicts at the three listeners

**2a and 2b · OW-26 and OW-27.** In [the two new loadings](FIXED_SUPPLIERS.md), the first payer at 4865 selects the prediction. Use one turn of 4025 as the unit. At 4650 and 4652 the first S receipt moves from one turn before T to one turn after. At 4433 it moves from one after to one before. All three predictions follow in the grouped pilot calibration using only earlier data for the price equations. A difference between the two loadings also survives a fixed shift between intake and posting at each receiving port.

[Exact prediction and held-out archive comparison](supplier_transfer.py) · [Earlier data](two_orders.json.bz2) · [Target data](fixed_suppliers.json.bz2) · [Date equations](SUPPLIER_DATES.md)

## Which books fix the predictions?

Keep a common pilot period and fixed positive prices per directed contact across the two placements and all specified loads. Use the [grouping and recursion](SUPPLIER_DATES.md#what-the-data-force-conditionally) for payment dates. Prices need not be reciprocal. The target calculation uses the source sites, initial preparation, receipt priority, load choice and service rule. It computes outgoing ports, incoming payers and the two relevant marks from the old preparation before opening the target archive. The payment model admits a witness with each transfer taking half a pilot turn.

* **First two gaps and one wait.** Take only C on [571332](TWO_ORDERS.md), ordinary priority. Keep the equality equations at 3440, 3633, 3635, 3822, 3826, 4025, 4224, 4437 and 4642. Express each target comparison as its half-turn witness value plus a linear form in changes to contact prices. On **both** AC and BC of 533557, at **both** priorities, the forms for the gaps at 4650 and 4433 and the T wait at 4646 reduce to zero by just those equations. Thus these data already predict the two signed gaps and the wait of one turn on AC and two on BC.
* **Third gap.** Keep the C equations also at 2917, 4027, 5088 and 5550. From B on 571332 include just the following three equalities of consecutive dates. Then all four forms for the 4652 gap reduce to zero as well. Removing any one of the three pairs leaves at least one form outside this reduced span. Other choices of equations are possible.

| Station on B | Postings from launch | Payers in ordinary priority |
|---|---|---|
| 2917 | 5 and 6 | 3086 and 3090 |
| 4869 | 7 and 8 | 4650 and 5092 |
| 4652 | 4 and 5 | 4439 and 4871 |

The station counts refer to equality equations. Evaluating them also uses signed ancestors and pilot dates at other stations. To predict a target date the recursion uses the calculated incoming contacts and the posting immediately before each local issue. No equality from either target loading enters the calibration above. This is a transfer check devised after seeing the data. The [native order forecast](FIXED_SUPPLIERS_PLAN.md) preceded acquisition.

Run `python3 -IBS supplier_transfer.py`. The replay compares every predicted match, port and relevant marker against the new records. Different ports can pay the same sink. It keeps the port ordinal even on such payments.

## One extra comparison after seeing the new books

After using **all** of 533557, even retaining every tied date in the witness at both priorities leaves each 4652 gap variable. [Exact elimination](supplier_dates.py) gives a nonzero remainder. Small changes in its free coordinates preserve strict inequalities. Adding just the last B equality in the table fixes all four gaps. Hence a single additional comparison suffices here.

There is a local reason to group this pair. On B, 4652 starts vacant. Two payments from 4439 lead to one issue to 4871. Now either of the next two receipts alone would fund an issue. The book instead has both receipts before the next issue. They belong to the same intake under the alternating service rule. Priority reversal exchanges them. The next two payments are to 4441 and 4439. On AC and BC the selected hits at postings four and six have a payment to 4441 between them. This separates the records on the law's own local clock.

## Limits of the physical reading

Suppose each link into 4652 takes half a turn to the grouped date. Let physical arrival on the higher priority link occur a quarter turn earlier, with the remaining quarter spent waiting to post. Keep that choice fixed across preparations at each priority. Both travel times are positive. The reader verifies that every local order survives. On B the pair is now physically separated by a quarter turn. The signed S minus T gaps on AC and BC become **−5/4 and +3/4** at ordinary priority or **−3/4 and +5/4** at reversed priority. A clock capable of resolving the two admissions inside B's intake would distinguish these accounts.

What still transfers? If a receipt on a given port precedes its grouped date by a fixed amount, the S minus T gap at a listener acquires the same additive correction in both arms. Each mark has the same last payer on AC and BC. Subtraction cancels both corrections. In listener order 4650, 4433, 4652 the changes in signed gap are **+2, −2, +2** in pilot turns. The conclusion is conditional on the common pilot calibration and stability of those offsets. A change of processing with load could break it. Neither the postings nor the calculation independently establish an elapsed physical period or a gravitational response.
