# A paid comparison of two observers’ fourteenth clock receipts

Observer 160 counts payments from 1601. Observer 417 counts payments from 422. A science signal makes a separate, labelled payment from 417 to 160 on each of two Level 202 guides. Can those observers compare the dates of their fourteenth clock receipts across preparations?

At its twelfth receipt, 160 buys one ordinary turn on its three doors. One payment goes to 417. The apparatus collects each deposit on arrival. Removing the three issues and their three corresponding receipts restores **every original book byte for byte** on both guides, including all labels, the science transfer and its eventual return to 1950. The matched blank reserves the same grants and leaves them unspent.

Write A for 417, B for 160, and A13 for A’s thirteenth receipt from its own payer. Each arrow below connects two local records through an actual matched payment. Times increase strictly along each path.

| Negative opening | B’s new report | Original labelled science | Sharp range for B14 minus A14 |
| --- | --- | --- | --- |
| 4/1/1603 | B12 → A13 | A14 → B14 | (0, 1) |
| 4/2/189 | B12 → A12 | A13 → B14 | (−1, 0) |

The last column assumes equal uniform periods for **these two** receipt clocks within each run. Its unit is that period. It follows by adding or subtracting whole periods from the recorded inequalities. Every interior value admits a dating of the full signed books. The report places B14 later in the first run and earlier in the second under this calibration. If one period represents the same duration across the two runs, the change is strictly between −2 and 0 periods.

The two paths also bound the combined time of the reverse report and the forward science payment. In either run, their sum is strictly less than the time from B12 to B14 minus one intervening A period. With equal uniform periods their combined elapsed flight is less than one period. This comparison works inside each run, with its own clock origins. The three grants purchase a reporting turn. Converting the reverse payment into a work distance needs a separate price measurement.

## Which assumptions do the books test?

- **Clock rate.** Without a uniform-period assumption the first run directly orders A14 before B14. Either order is possible on the second. Even uniform clocks with a small rate difference change the conclusion. Dates Aₙ = n and Bₙ = (101n − 13)/100 fit every recorded order on both single-report runs, with other events freely interpolated. They give the same B14 − A14 of +0.01 on both. The sign comparison therefore tests phase transfer jointly with equal uniform local rates.
- **Direction and source.** Reversing who pays at the twelfth mark preserves all original words and leaves both upper bounds unbounded when only A and B are timing standards. Withhold the science launch and the report from B alone leaves both lower bounds unbounded. The finite intervals use both the original signal and the independent reverse payment.
- **An actual round trip.** Arrange for the recipient to reply after its own sixteenth mark. The outward and return contacts now enclose both fourteenth receipts on both openings, in either calling direction. The two intervals survive. Every original science issue, receipt and label matches after report deletion. Some later pilot labels change. Repeating with both calls triggered at mark 20 gives the same two intervals on the live round trips.
- **A deliberately interfering control.** Calling immediately after mark 14 changes the original sequence of directions in three of four live opening/caller combinations. On the 189 guide a mark-14 call from 160 directly puts B14 before A14, but also changes the science record. Only the earlier, clean report supports comparison with the original books.
- **Transfer to an unreported exposure.** The clean report preserves every original measured entry after deletion. The unreported [original books](MARK14.md) still admit overlapping phase ranges. Extending the sign reversal from the reported trials to those exposures needs a premise that the physical reporting operation preserves that duration. This tests the offset premise of the [relay-wait calculation](RELAY_SHARE.md). Establishing an absolute clock period and a shared conversion to work distance remains open.

## Reproduce

The cold check reads [all 144 signed exposures](mark_reports.json.gz), pairs each reporting debit to its recipient and compares all original science labels. From this directory run `python3 -IBS mark_report_read.py`. The [native acquisition](mark_report_acquire.py) repeats the same 144 exposures at collars three and four, including marked and unmarked launches, matched quiet books, and reserved but unspent requests. Run `python3 -IB mark_report_acquire.py` with the model environment. Both collars return identical records for every exposure. Each pilot makes 36 complete turns on each preparation.

### What the exchanges price

Count just the time between the issue and receipt of the B→A report and the A→B science payment. On each opening, those two passages and **one complete pilot interval at A** fit strictly inside B’s interval from mark 12 to mark 14. This is a same-run comparison. No common clock origin is required. With uniform periods `P_A` and `P_B`, the two passages together take less than `2 P_B − P_A`. If their periods are equal, the two passages together take less than one period.

A work survey on each original guide prices the contact symmetrically using purchases from its two ends. As a *trial calibration*, carry that price into the reported run and assign both directions the same travel duration per unit of purchased length. The two exchanges then give a strict upper limit of **0.615588 pilot periods per unit** when the periods are equal. Checking every entry admits two different common choices across both reported guides and all sixteen originals. They also fit both guides when the two receivers [independently report at their own twelfth marks](EARLY_REPORTS.md). One assigns **0.61** period per work-distance unit and **0.005** period per science relay. The other assigns **0.01** and **0.49**, respectively. Each pilot can establish its phase anew at enrollment. [Exact dates and bounds](report_travel.py)

If both rates and the *relative* pilot offset must transfer from one opening to the other, take the A14→B14 science flight on 4/1/1603 and the B12→A12 report on 4/2/189. Adding those two inequalities cancels the offset. Their flight times sum to less than **twice the difference between B’s period and A’s**. In particular B’s period must be longer than A’s. Under the same reciprocal work calibration, the period difference exceeds **0.81116 times the conversion**. With A’s period as unit, a conversion of 0.61 would require B’s period to exceed A’s by more than 49.48%. An exact alternative with a 1% period difference fits both single-report guides when every science flight and reverse report takes *at least* 0.01 period per unit of purchased length. Other workers’ clock dates are free in that check. [Unequal-rate certificate](unequal_rates.py)

Run `python3 -IBS report_travel.py` and `python3 -IBS unequal_rates.py`.
