# Which clock reports first?

On both Level 202 openings, **the same two observers reverse the order of their twelfth clock readings**. Observer 417 counts payments from 422. Observer 160 counts payments from 1601. Each buys a turn on its own three doors immediately after its own twelfth receipt. They use the same independent trigger on both preparations. One ticket in each direction crosses their shared contact. They can match each ticket to its recipient and read the following chains in their books. A denotes 417 and B denotes 160.

| Negative opening | Order of recorded contacts | Round-trip bound |
| --- | --- | --- |
| 4/1/1603 | A12 → A pays B → B12 → B pays A → A13 | Within A’s twelfth-to-thirteenth interval |
| 4/2/189 | B12 → B pays A → A12 → A pays B → B13 | Within B’s twelfth-to-thirteenth interval |

The outward and return payments have positive flight and local handling times in every strictly ordered dating. Their combined elapsed time is less than one interval on the observer who sent first. Their total includes the other observer’s wait for its own twelfth receipt. The bound uses one observer’s local interval on each preparation. It needs neither a remote clock rate nor a conversion from work to distance.

The order reverses with the tagged science pulse, with its ink removed, and with the science launch withheld. Thus these records distinguish the preparations even in the quiet controls. Comparing rates is unnecessary to establish which mark came first. The labelled science pulse follows the reports, so the reversal supplies no evidence that this pulse caused it. Each reporting turn spends three grants. Deleting both turns’ twelve paired entries recovers all original books and every original label. Deleting just one turn recovers the matching single-reporter exposure exactly, in either direction. These are conclusions about instrumented histories. Carrying the measured dates to an exposure without reports requires evidence that measuring preserved the elapsed times.

## An independent test of rate and phase transfer

Keep 160’s twelfth-mark report, but have 417 call after its first mark and wait for a reply. On 1603, the new ticket puts A1 before B1. The original tagged science payment puts A14 before B14. On 189, the reply from 160 puts B12 before A12. If both clocks have uniform, possibly unequal periods and transfer their rates and relative phase, the signed difference D(n) = time(Bₙ) − time(Aₙ) is the same affine function of ordinal n across openings. Then D(12) = [2D(1) + 11D(14)]/13 is positive. The recorded reply requires it to be negative. Calling after A2 instead gives the same exclusion. The books alone do not distinguish which rate or phase changed, nor do they establish uniformity of physical clocks.

Allow the relative phase to change across openings and keep each pilot uniform within an opening. The full books of the first-mark call give exact open intervals for the ratio of 160’s period to 417’s, (1/2, 12/11) on 1603 and (1/2, 11/10) on 189. They overlap, so the results admit the same rate ratio with different phases. Original directions and ink survive the early and independent protocols. The [single-report experiment](MARK_REPORTS.md) gives distinct bounds for the fourteenth receipts and checks an intervention that disturbs the original science.

The [cold reader](early_report_read.py) matches all debits and credits and checks every original book against the independently acquired [first/second-mark calls](early_reports.json.gz) and [dual twelfth-mark calls](twin_reports.json.gz). Run `python3 -IBS early_report_read.py` in this directory. To repeat all 40 exposures at both collars three and four, run `python3 -IB early_report_acquire.py` in the model environment. Both collars give the recorded books byte for byte.

[Eight paid return trips, a held reading at 320 and the exact reciprocal flight interval under uniform clocks](repeated_reports/README.md)
