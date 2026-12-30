# A common rate for the two receiver clocks

**About two payment receipts at 1950 per receipt interval at R.** R (62742) counts only payments arriving from 62737. Observer 1950 counts only payments arriving from 1945. Both can keep their own notebooks. The experiment connects their clocks with an acknowledged message and a reply. The senders differ. Repeated affirmative readings from one common sender would be a weaker test.

## What the two observers can prove

At its 437th received mark, 1950 buys an acknowledgement. Its payment to 1945 starts a chain that reaches **R’s 493rd receipt from 62737**. A return chain from that receipt ends before mark 1,170 at 1950. After 200 more guide marks a second acknowledgement brackets R’s 593rd receipt between 1950 marks 637 and 1,370. These are comparisons of ordered, signed local records. In the 752 participating notebooks each repeated block has exactly one R receipt from 62737 and two 1950 receipts from 1945. The two paths to R's receipt and back advance by 273 and 93 blocks respectively. [Receipt-to-receipt checks](received.py) · [Acknowledgement records](../ruler/feedback/README.md)

The native held preparation checked 420 consecutive blocks. The finite repetition proof translates the second restored acknowledgement by N = 2²¹ source intervals with the stated inventories. In this extended experiment R’s first endpoint is bracketed by 1950 marks 437 and 1,170. Its last endpoint is bracketed by 437 + 2N and 1,170 + 2N. Therefore:

* **Counting only.** Any ordering compatible with the notebooks puts **4,193,572 to 4,195,036** marks of 1950 between the two R endpoints. Both inner endpoints are strictly inside and both outer endpoints are strictly outside. This bound requires no uniform clock, transit time or synchronization.
* **Timing with 1950’s own unit.** If 1950’s received periods are uniform, the ratio of one such period to the **mean R interval** is strictly between N/(2N + 733) and N/(2N − 733), approximately **0.49991263 to 0.50008740**. R's individual intervals may vary. The millions of intervals here are the conclusion of the finite repetition proof. The measured held exposure supplied its repeating records and restoration control. [Finite extension and its inventory](../ruler/feedback/certificate.py) · [Second restored reply](../ruler/feedback/paired.py)

This resolves a previously ambiguous choice on the recurrent apparatus. In the earlier, separately prepared train and guides, ratios of 1/2 and 3/4 both fitted. Only 1/2 of those two can describe the joined mean with uniform 1950 marks. Transferring the mean to one of the first five new-bit deliveries, identifying a particle’s rest frequency, or predicting the delay produced by a weighed source each needs a further comparison on the named preparation. No global clock is used.

## Do uniform clocks fit the finite records?

The complete joined orders on 21 finite exposures admit R marks at dates 2i and 1950 marks at j, for mark numbers i and j. This uses different paid sources at the two receivers. The finite books alone allow an open R-to-guide period ratio from 451/592 to 652/265 if both periods and one relative phase are to transfer. At ratio two, the permitted offset of R’s first-index origin spans (−548, 184) guide periods. The narrow *mean* above comes from the longer, proved repetition. The sign and time of a single leg require independent measurements. [Cold check on the complete orders](receiver_dates.py) The exact two-to-one setting also extends through the finite repetition. Strict dates for a complete block fit between the observed prefix and suffix, and the next copy can start two guide periods later at every station. [Periodic construction and native cut](RECEIVER_DATES.md)

## Can an observer predict a single return?

An independent check froze twelve local waiting times using the other fourteen preparations for each held route. Each wait depends on the incoming door, the outgoing door and whether the relay saw a pilot mark before its next issue. Given the last relay’s counts, 1950’s withheld return landed in the one predicted bin on eight exposures. The other eight forecasts included two bins and covered the actual reading. When all intervening relays contributed timing reports, twelve exposures contradicted the fitted settings before the return, and four gave the correct bin. Counting guide legs alone already predicts all sixteen return bins on this apparatus. A correct endpoint forecast and transferable timing of all intermediate events are distinct empirical tests. [Held forecasts and controls](return_bin/README.md)

Run `python3 -IBS received.py` here and `python3 -IBS forecast.py` and `python3 -IBS full.py` in [return_bin](return_bin/).
