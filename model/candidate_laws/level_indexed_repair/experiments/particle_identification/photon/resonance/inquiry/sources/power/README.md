# One receipt moved by one credit changes a paid power reading

On its first 82 credits, observer 160 receives **27** payments from 417 after a launch at either 1940 or 2035 and the same 38-grant inquiry. Twenty-six of the 27 land on identical credits. The remaining payment lands at credit **69** for 1940 and **68** for 2035. These are the closest distinct origins by shared initial payer sequence among the equal-count alternatives. The four-dwell pickup separates them at a common power threshold of 3. [Source trials](../README.md) · [Independent pickup calibration](../../../README.md)

| Launch | Predicted power in single-impulse units | Observer 1601's actual payers at credits 83, 84 |
|---|---:|---|
| 1940 | 2.28920–2.45817 | 1606, then 160 |
| 2035 | 3.22000–3.38834 | 160, then 1606 |
| 1947, which first pays 1940 | 2.28920–2.45817 | 1606, then 160 |

When normalized by the aligned 27-impulse power \(27^2\), the first two intervals are 0.0031401–0.0033720 and 0.0044170–0.0046480. The same threshold is then \(1/243\). With the relative phase erased between payments, all three trains give power 27 and the positive report. Each comparison forks the same retained bank with four grants at each reporting payer. The 2035 half-service also delivers credit 83 to 160; the reader latches the first 82 receipts and ignores the extra receipt when forming the report.

For a gap of \(k\) credits use the real part of observer 2603's independently calibrated four-dwell moment, including its half-code uncertainty. The power is 27 plus twice the sum of these real parts over all pairs of drive receipts. Summing absolute errors with each gap's multiplicity gives the intervals above. Subtracting the two lag histograms first gives the sharper common-calibration prediction **0.91533 to 0.94565 more power** for the earlier drive. The measured report is one threshold comparison; it does not resolve that entire interval.

The script surveys all 18 archived inputs before taking the three selected source preparations. Receiver 1601 registers the paid reports on both physical collars. The positive contrast belongs to the train elicited by the funded inquiry. The original single capture has the same 417→160 word in all three cases, and the upstream 1947 control passes the same power test as 1940.

Run `python3 -IBS power.py` for the independent readout or `python3 -IB power.py --acquire` to reproduce the native prefixes and all six reports on widths 61 and 79. [Paid reports](reports.json)
