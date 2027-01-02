# Can a longer work test recover the pulse rate?

**2a and 2b · OW-03/30.** At 11 and 18 the same four pulses occur on the same payments in two trials. Every separate probe gives the same fresh signed records on both. **Give 11 and 18 one unit each together** and the first entry at 11 distinguishes the trials. The difference comes from which side gets to pay first. This is a useful control on the interpretation of a second measurement.

[Native records](paths.json.gz) · [Acquisition](acquire.py) · [Independent replay](read.py) · [Earlier single probe test](../README.md)

## What 11 and 18 see

Use complete Level 0 opening 1744, placement 1, stock four. Give one unit to 36 and let it clear. Give one more to 33 either **early**, before the release, or **late**, after the release has cleared. Clear this unit separately. The release gives 240 to 1 and 240 to 0 when 0 first reaches two new receipts. Keep the [existing pulse readers](../../frequency/README.md).

| Reading | Late | Early |
|---|---|---|
| Mark at 11, posting since release | 326, 356, 386, 416 | 326, 356, 386, 416 |
| Payment number from 11 to 18 | 54, 59, 64, 69 | 54, 59, 64, 69 |
| Issues at 18 upon arrival | 127, 139, 151, 163 | 127, 139, 151, 163 |
| First entry at 11 on the joint probe | Receives from 18 | Pays 0 |

Even the signed contacts at postings 301–420 of 11 and 241–336 of 18 agree. So do reports 48–70 from 11 as dated by 18. Earlier history can differ. At the end of the joint probe each directed contact has the same count on both trials. On fresh copies, clear 11 then 18 separately, or clear 18 then 11 separately. Either choice removes the contrast between early and late on **every** signed probe record.

The laboratory supplies joint admission. The next side due for service differs between the trials. With only one side funded, an initially empty side makes no posting. With both funded, the first side can be read at 11. This explains the result classically. It gives no evidence by itself of a quantum phase, free evolution or an elapsed time.

## Why adding more separate probes cannot give a universal price

Price a job by the minimum number of equal-cost unit grants, called bids, that must clear separately after the release before the job succeeds. Any worker can receive each bid. Use one fixed job that reads only the fresh signed contacts from its own probes. It may use all 38 books, choose the next probe from the results so far and use any finite number of probes. Start with one site active. Exclude earlier history, empty service steps, bid information and absolute clock offsets. Prices are finite and the laboratory must allow the same remaining operations in both trials.

Suppose every quiet start costs at least **one bid more** than a common positive price P on every single-rate start. Quiet means no marks in the measured windows. Single rate means four marks in each, 30 postings apart at 11 and 12 issues apart at 18, on matching payments. Even these two requirements contradict the following measurements.

1. Starting with 36 alone gives the single rate. Take a cheapest list of P bids. Call its first site u.
2. **For 37 sites**, move that first bid before the release, immediately after 36. Thirteen of these starts are quiet and 24 give the single rate. In each comparison the counts of all signed contacts after the moved grant and the release have both cleared agree with those on the original trial after its first bid. The remaining P − 1 bids suffice on a trial that should cost at least P.
3. **For u = 18**, start with 18 alone. This trial is quiet. Bid at 36 instead. The same agreement holds. This time the quiet trial succeeds with P bids including the replacement, although it should cost more.

Why can the same job be run? At clearance each worker retains one unit. The same outgoing counts from the same opening give the same next ports. The replay checks these statements independently. In eight comparisons the side due next differs. Starting with a single funded site brings the trials to identical service at the first payment, since an empty side has no eligible payment. The replay checks all 38 such choices on each difference. Induction on the new records now gives the same further bids and probe responses for a copied bid list and the same job, including choices based on fresh results. If P is at least two the next bid itself supplies this first payment. In that case even the first probe can fund both sides.

This rules out the price pattern 2, 1, 0 for quiet, single and double, and any positive common single price below every quiet price under these conditions. It leaves the [seven recognized starts](../../frequency/third/forecast/README.md) intact. It also leaves open work absorbed **during** a pulse and different physical signals with the same count rate. It makes no claim about every possible energy measurement.

Run `python3 -IBS read.py` here. The checker replays all 38 comparisons and three separate probes at 26, 13 and 16, plus the joint and separated control at 11 and 18. Run `python3 -IB acquire.py` with the simulator dependencies to regenerate the archive in memory. Each comparison uses both receipt priorities and both traversal directions. This was a retrospective search. Repeated copies verify deterministic results.
