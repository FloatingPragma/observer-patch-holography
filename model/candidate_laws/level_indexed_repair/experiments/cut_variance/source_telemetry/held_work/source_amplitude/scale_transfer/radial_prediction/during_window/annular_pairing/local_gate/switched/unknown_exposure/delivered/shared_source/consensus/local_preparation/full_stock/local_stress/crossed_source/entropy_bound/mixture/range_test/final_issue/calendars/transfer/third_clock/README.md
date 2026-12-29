# Two matched receipts change causal order

On placement 10, observer 30 receives its payment from 15 before observer 45 receives the seventh probe reply from 66. On placement 11, the reply reaches 45 before the payment reaches 30. In each case an unbroken chain of paid contacts and local journal order forces the comparison. Neither an assigned time between observers nor a distance model enters this result.

| Matched incoming ticket on the two post-survey preparations | Payer's receipt credit | Recipient's receipt credit on 10 | On 11 |
|---|---:|---:|---:|
| 15 to 30, door 2, ordinal 667 | 1957 | 1895 | 1895 |
| 66 to 45, door 2, ordinal 683 | 1990 | 1974 | 1973 |

Both tickets carry payload 31. In both preparations 66 issues the second ticket as its next direct payment to 45 after the seventh request, ordinal 659. A payer's credit in the table is read in the payer's own journal. For 30, the common opening, compact local history and funding match through the cut before the probe. Its new records match through 22 further receipts, including the enrolled payment. Each record in this comparison includes local order, peer, directed ticket ordinal and payload. The counterpart tickets belong to two separately prepared histories.

**How the order was established.** On 10 the locally ordered acts run from 30 through 47 and 26 to 45. Observer 45 receives the last contact at 1973, then receives 66’s reply at 1974. On 11, after receiving 66’s reply at 1973, 45 pays 26. The chain then runs through 13, 4 and 15 to the enrolled receipt at 30. The reader checks the issue and receipt for each crossing and the order at each connecting station. This pools the named participants’ archived records after the runs. No single participant was shown receiving both chains of evidence. [Paid chains, both local credits and ticket identities](readings.json)

**What a third clock tests.** Suppose one common coordinate date is assigned to 30’s receipt 1895 in both preparations and another to 45’s receipt 1973 in both. The first chain would put the former strictly before the latter, and the second would put them in the reverse order. Those two calendar assignments alone are inconsistent with strictly increasing causal dates. No assumption about 66’s calendar is required. In particular, 45 at credit 1973 received from 26 on 10 and from 66 on 11. Equating the dates of those different events is a transfer assumption. Within either one of the records the order is consistent.

Observer 103 supplies a control. Its local history and funding are identical before the probe at credit 1669. Its first new receipt comes from 136 on 10 and 138 on 11. Even if equal local receipt numbers at 103 are assigned the same coordinate dates, both earlier accounts of the seventh reply still fit. The reader holds the published 45 and 66 receipt calendars fixed, supplies one increasing 103 calendar across both placements and accounts, and verifies a strictly positive advance on every enrolled causal edge. The 103 chart is a compatible assignment. Establishing an independent physical calibration would require new measured comparisons. [The two candidate timing accounts](../README.md)

From this directory, run `python3 -ISB read.py` for the ticket checks and the third-clock control and `python3 -IB opening.py` to remount the starting local books with the simulator. [Enrolled post-survey records](openings.json.gz)
