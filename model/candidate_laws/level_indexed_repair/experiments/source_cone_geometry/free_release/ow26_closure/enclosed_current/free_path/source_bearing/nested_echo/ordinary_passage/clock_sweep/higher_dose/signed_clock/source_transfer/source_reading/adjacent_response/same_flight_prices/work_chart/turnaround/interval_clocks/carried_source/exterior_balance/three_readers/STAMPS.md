# Which news reaches the three readers first?

**2a and 2b · Bounded Level 202, seed 1477.** At observer 14's
first receipt on the original cut at 25, the latest report from 0
reads **157** on the probe from 7 and **154** on the probe from 52.
Both payments come through the same door at 14's credit 158.
The [identical payment words](README.md) leave out a difference
that 14 can read before the disputed events.

## One local comparison

Use the [registered test](STAMP_PLAN.md). A receiver updates each
registered report to the larger of the counter already held and
the one delivered. Each reporter counts its own receipts. We
retain the live updates at the named readers in matched follow-ups
with the usual reporters 0 and 5. The apparatus marks the probe
opening on each local record. The archived compact words alone
do not contain the updates.

| Latest from 0 | At 14, first | At 14, second | At 31, first | At 46, first |
|---|---:|---:|---:|---:|
| Before each probe | 153 | | 153 | 153 |
| From 7 | 157 | 157 | 157 | 157 |
| From 52 | 154 | 156 | 156 | 156 |

On the cut at 25 those four receipts have local credits 158, 159,
105 and 90. The target receipts are 161 at 14 and 92 at 46. The
four early reports precede every target that occurs, by the order
of the paid transfers alone. The second report at 14 agrees with
the first at 31 and 46. The increases between 14's reports
are zero and two. No conversion of clock rates enters this test.

* In the eight pairs with both targets present, 0 had credit 156
  at launch. Its first report at each reader is one above that
  credit exactly for the probe from 7. **48 of 48** predeclared
  comparisons pass. The 5 report ties in every pair. The targets
  were known in advance. The reserved data were the reports.
* Under withdrawal at 25 this test still identifies the buyer
  in 6 of 6 cases. Under withdrawal at 12 it does so in **2 of 6**.
  There 0 starts at 153. The 5 report separates only at 14.
* The local increase of four from the previous 0 report distinguishes
  7 on all twenty probes. This retrospective check counts repeated
  preparations.

## Which targets will exist?

Combine the first 0 report at 31 or 46 with the
[exterior measurement](../README.md). At 12 and 25 a price of three
signals removal of the moving surplus. At rest, prices three and
four both preserve the two targets. Identify the cut before using
the price.

| First 0 report | Moving surplus removed | Other measured cases |
|---|---|---|
| 157 | Neither target | 46 first |
| 156 | Only 14 | 14 first |

This accounts for 18 of 18 probes with a target meter. The two
reference controls have both targets and no target meter. At fixed
buyer on the cut at 25, the pre-probe words at the readers agree
between retention and removal. Each shorter sequence of payments
and each sequence of received 0 and 5 marks is a prefix of the
longer one. The price adds information here. It is available by
pooling records. It was measured at 12.

## News held over from before launch

Reconstruct possible reporter columns from the [opening
books](past.json.gz) by matching per-contact ordinals. Each
issue carries the latest receipts its payer has learned. The
receiver can incorporate them only at the matching credit.
The resulting columns for 0 and 5 reproduce the [live
measurements](stamps.json) including the incoming reports. The
other columns are reconstructions of passive registrations.

Of the 64 nonbuyers with identical nonempty probe words, **only
3 and 10** distinguish the two buyers at these readers before
either target on both histories. Compare three receipts at 14,
three at 31 and one at 46. In every matching pair the distinction
appears only on the first receipt at 14. The marks from 3 and
10 are (101,90) versus (98,89). By 14's second receipt both
are (101,90). Neither reporter has been visited on either path
to that first receipt. Observer 0 already had (101,90) and
relayed them on the path from 7. Resetting counters at launch
would have missed both.

A different comparison fixes the buyer and varies withdrawal
at 25. Across **all** potential reporters, none separates the
cases on the first receipt at 14. Only 25 does so on 14's second
and on the first at 31 and 46. Its values 113 and 114 recover
the price at 12 by subtracting 111 on this preparation.
[The new buyers](TRANSFER_PLAN.md) test whether this and the 0
report suffice on one copy. These are predictions about ordered
payments. Neither a physical travel time nor a gravity response
has been calibrated.

Run **python3 -IBS stamps.py** for the signed books and forecasts.
Run **python3 -IBu stamps_native.py** with the law's native build
and NumPy to repeat both service orders. The new files retain
the opening words and the three readers' receipt updates during
the probes. The payer's own credit is included for audit only.
