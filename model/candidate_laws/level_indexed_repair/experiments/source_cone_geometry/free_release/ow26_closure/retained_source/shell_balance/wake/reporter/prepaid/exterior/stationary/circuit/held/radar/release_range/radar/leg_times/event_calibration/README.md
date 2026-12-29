# Counting issues as well as receipts fails on a held radar return

Could each observer date its journal by adding one fixed amount for every incoming payment and another for every outgoing payment? The first parked echo admits that calibration. **The last parked echo rules it out, even if all four amounts are refitted on that shot alone.** A routing control on the same B3 source admits a fit. [Registered echoes and source controls](../../README.md) · [Receipt-only comparison](../calibration/README.md)

### Two windows decide the question

Give observer $h$ the candidate date $o_h+a_h R_h+b_h I_h$, with $R_h,I_h$ its receipt and issue counts through the entry in question. Each observer has separate positive increments and each preparation may have fresh offsets. This is a proposed local dating instrument. No established modular duration enters its definition.

Number the fresh entries in each observer’s book from 1 on the last parked shot. All four comparisons across stations below follow from paired issues, receipts and local journal order. The parenthesis identifies the two ends of the same payment where applicable.

| Earlier → later events | What their elapsed intervals must satisfy |
|---|---|
| 20#2 (issue to 27) < 27#7 (issue to 10) < 27#9 (second issue to 20) < 20#3 (its receipt) | One receipt step at 20 encloses a receipt and an issue at 27, so $a_{20}>a_{27}+b_{27}$. |
| 27#13 (third issue to 20) < 20#6 (issue to 23) < 20#7 (reply from 23) < 27#15 (returned echo) | One receipt and an issue at 27 enclose one receipt step at 20, so $a_{20}<a_{27}+b_{27}$. |

Both windows belong to one experiment. Changing offsets, units or the duration of 20’s intervening issues cannot reconcile them. Their receiving doors identify one possible distinction to test. If 27’s two prices are constant, the first receipt at issue here, from 27, must take a larger increment than the second, from 23. On this late shot, costs of 5 and 1 for 27’s receipts and issues and 9 and 1 for 20’s receipts and issues fit the complete order if a receipt at 20 from 23 costs 1 instead of 9. This fit describes a single specimen.

### Train on the first echo, then hold the costs fixed

To remove an arbitrary common scale, choose the least sum of four positive integer costs that fits the first parked shot. In the order $(a_{27},b_{27},a_{20},b_{20})$ the unique minimum is **(2,1,1,1)**. Only for this training shot, set 27’s origin to zero at the start of the fresh-entry counts. The offset at 20 can be any number strictly between 4 and 5. The complete seven-gap echo lasts 5 fitted units. The outward and return waits at relay 20 consume 1 and 2 respectively. The two outer flights together consume 1, and the two inner flights plus 23’s turnaround together consume 1. Every positive division within either budget fits. Consequently no individual flight or target wait has a positive lower bound in these units.

At the middle parked cut the same training costs demand an offset strictly above and below 4. On the late parked cut the lower limit is 12 and the upper limit is 5. Of the [eleven turnaround and relay programmes](../../turnaround/README.md), the late early-funded relay using the ordinary mounted queue passes with the training costs held fixed. Giving that relay immediate permission on the same funding fails. On the three *unparked* shots the least-sum integer training fit is (2,1,3,1), which passes the middle shot and fails the last. A joint fit (10,3,14,3) does realize all three unparked records. Measuring proper durations still requires an independent calibration of these event increments.

Run `python3 -ISB read.py` for the [exact replay](read.py). For each pair of comparable entries at 20 and 27 the reader translates their signed order into an offset bound. It checks the complete interval of permissible offsets, tests an exact rational witness wherever the interval is open, and extends those dates to every other recorded endpoint. The parked exclusion uses only the two displayed windows and no numerical optimizer.
