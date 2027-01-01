# Which payer sets the rate? · 2a, 2b

Between receipts 12 and 60, A, B, C, U, V, Y and Z each count **16 arrivals
from each of three payers**. Compare this with each payer's own receipt
count on its latest direct payment at those two endpoints. All 630 changes
are **48**. The 68 registered peer histories, including indirect reports,
also advance by 48. These comparisons share the same transactions.

Run `python3 -IBS check.py` here. The [four earlier books](../intake.json.gz),
[18 Level 202 controls](../returns.json.gz) and [eight longer books](../rate_error/trains.json.gz)
include overlapping prefixes. The longer runs cover masks 19, 22, 25 and 28
at both priorities. The 210 reader histories have 60, 72, 86, 87 or 88
receipts (126, 28, 12, 40 and 4 histories respectively). We use every
available receipt, including the last partial cycle.

## Why the comparison works

Match payments by directed contact and serial number. At the reader's
receipt count n, let q count arrivals from one payer and c be that payer's
receipt count at the last such issue. Start after its first payment.
Let f be the position of its first issue to this reader among all its
issues, b its number of opening issues before receiving anything, and d
its issue count through the matched payment. The books verify both
premises at every match, including the endpoints.

    d = f + 3(q − 1)       0 ≤ r = b + c − d ≤ 2
    3q − c = b + 3 − f − r

Cycling through three outlets supplies the first equality. Paying out a
burst of at most three down to one retained unit supplies the bound when
b equals the opening surplus. The proof uses the observed count bound
directly. A change of retained stock would require a fresh check.

Thus over **any** interval with direct stamps at both ends, the two
estimates of the payer's rate relative to the reader, 3Δq/Δn and Δc/Δn,
differ by at most 2/Δn. Summing the three residuals gives width at most
six once all three have paid. Across 14,440 receipts the largest observed
widths are two individually and three summed.

## What the timing resolves

* Both wrong choices of payer stamp pass the 48-receipt rate comparison.
  The receipt code already identifies the payer. The width check rejects
  all 1,260 wrong stamps in full receipt order. At [intake closes](../rate_error/closes.py)
  alone 280 of those substitutions pass.
* Exact repetition fails on 138 of 35,102 eligible 12-receipt windows.
  The first departures from four arrivals and twelve credits occur at Z
  over receipts 69 to 81. The endpoint bound survives all of them.
* A routed report may carry newer information. On 43 of 4,059 comparable
  adjacent entries the registered stamp is ahead of the direct stamp.
  The verifier checks the routed reports separately against their payment
  histories.

This calibrates receipt counts against one another on these books. The
identity allows unequal intervals between receipts and does not specify
flight durations, elapsed seconds or the energy of a signal.
