# When the same first trip leads to different later payments

**2a and 2b · Opening 1522.** On the [44 reporting controls](POST.md#controls-on-the-same-bank), omit one unit at 228 on turn sixteen. The next release at 226 gives exactly the same signed trip as on complete funding. Repeat the release, one unit after each clearance. All 44 pairs give different endpoint payer lists by release eleven. On four pairs the second release already differs. An observer at 226 can separate those four by the identity of a payer in two positive records.

## A prediction before repeating

Use the same warming, two adjustments, two marks and fifteen fully funded turns as in [the first experiment](POST.md). Starting from the earlier paid books, calculate the last issue door at each worker. The full sixteenth turn restores every next door. For the omission, route the remaining 429 units one at a time until collected. The final next doors are independent of the service order by [least action](BOUNDS.md#what-the-cost-buys). Indeed, if one legal service first exceeded the completed issue count of another at a worker, each neighbour could have sent at most its own completed number of payments to that worker. There would be no surplus for the extra issue. Exchange the services for equality.

In all 44 cases the only changed next door is at 228. Its neighbours in issue order are 269, collection and 183. With complete funding its next issue goes to 183. With the omission its next issue goes to collection. This predicts each subsequent single-surplus path until collection, including any changes to future doors. Carry these changes into the next job. The first job never reaches 228. A later difference in the path need not yet change either endpoint list.

## Local comparison and native result

One job is one grant at 226 after settlement, followed by settlement without further funding. Use the list of incoming payers at each of 226 and 389 **within each job**. A matched return is also checked. These lists require identified jobs and a supplied clearance at each cut. Neither observer infers a missing payment by waiting a fixed number of service steps.

| First job with a different payer list | 2 | 3 | 4 | 6 | 9 | 10 | 11 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Same earlier reporting entries at both endpoints | 4 | 6 | 2 | 1 | 2 | 13 | 4 |
| Different earlier reporting entries | 0 | 0 | 0 | 3 | 0 | 2 | 7 |

The [native records](repeat.json.gz) agree with the predicted signed paths for all 968 releases. At least one list changes at the first change of the joint answer in every pair. With the job boundaries discarded, only 15 pairs have a differing payer at the same positive receipt number at either endpoint within this window. In the other 29 one list can end before the comparison becomes available. The absence of such an ordinal is a statement about the eleven jobs.

**A positive comparison.** For second donor 51, count new receipts from the start of the first release at 226. The two arms agree on the preceding payers. Both reach the selected ordinal within three jobs.

| First setting | Receipt at 226 | Full funding | Omit at 228 |
|---|---:|---:|---:|
| 1/0 or 1/3 | 7 | 277 | 191 |
| 6/0 or 6/3 | 6 | 277 | 191 |

For the second row, 389 also reaches receipt six on both arms within five jobs. Its payer is 450 or 328 respectively. The observed histories agree for the original question through the first trip. Adding a later reading separates them. This limits how far one may extend the earlier equivalence without further tests.

Run `python3 -IBS later.py` to [reconstruct the forecasts](later.py) and check the signed entries at 226, 389 and 228 and the full route digests. Run `python3 -IB repeat.py` for [native reproduction](repeat.py) with NumPy and the reference engine. The first fifteen turns are shared. The two branches retain their own later payments without a reset. The laboratory supplies the funding and clearance protocol. These are receipt ordinals, with no duration assigned.
