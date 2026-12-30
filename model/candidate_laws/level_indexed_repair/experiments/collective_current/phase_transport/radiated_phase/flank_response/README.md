# Can a single travelling signal account for two flank receivers?

**At local tick 11 observer 62737 receives zero payments from 62832 on both the delayed second release and the blank.** The near receiver's record and the first release predict a deficit of one if the two receivers are fixed linear filters of a common scalar signal on these clock bins. A counter with one simple funding constraint predicts the actual zero. It also predicts every registered flank reading at three observers on the two train spacings and the joint launch. Later receipts test its limits.

## Which receipts are compared?

On the original [radiated pulse experiment](../README.md), take the two independently selectable funded release paths and their joint, order-reversed and blank controls. At 64157, 62751 and 62737 use the original 64132, 62748 and 63112 clock payers respectively. In every clock intake closed by a subsequent issue, count the payment from flank neighbour 64146, 62746 or 62832. Each recorded count is zero or one. Both ends of every flank and clock contact agree. The two delayed four-tick arms share one opening with the same six initial entries at each outer reader. The two collar and service-order settings give the same result. These preparations and local tick correspondences define the comparison.

| Delayed four-tick preparation | 64157, difference from blank | 62737, difference from blank |
| --- | --- | --- |
| First source only | −1 at tick 3 | −1 at tick 7 and +1 at tick 10 |
| Second source only | −1 at tick 7 | Zero through tick 11 |
| Both, in either preparation order | −1 at ticks 3 and 7 | −1 at tick 7 and +1 at tick 10 |

Suppose each preparation provides an arbitrary causal scalar sequence and each receiver applies its own fixed causal linear time-invariant filter after blank subtraction on this clock grid. Different fixed receiver delays or gains are allowed. With near outputs A and B, and far outputs C and D in the same source order, the convolution difference A*D−B*C must vanish. Represent tick 1 by degree zero. Its degree-12 coefficient is −1: B and C each have −1 at tick 7, whereas A's −1 at tick 3 multiplies zero in D at tick 11. Unknown tails cannot change this coefficient because the other factors vanish at ticks 1 and 2. Setting it to zero would require a **−1 relative** far reading, when the measured far blank already records zero. The two-source addition control passes on both receivers throughout these eleven ticks. Selecting the flank channels and this comparison was retrospective.

## A scalar account with a detector limit

Use a delay of two receipt marks per station interval, the shift measured on the original travelling pulse. At each downstream tick add that receiver's measured **blank** flank count to an initially empty queue. An upstream deficit relative to its own blank holds the output at the corresponding delayed tick. On any other tick release at most one from the queue. No source label or downstream science reading enters the calculation. This is a possible account of the records. An independent measurement of this particular queue inside a detector was not made.

On the delayed four-tick pair, the first deficit blocks the usual far receipt at tick 7. At tick 10 the blank has stopped paying and the saved payment appears. When only the second source fires, there is nothing to remove at tick 11. On the two-tick pair the two deficits can queue two returns: one is paid at tick 10 and the other at tick 11. The summed single-source responses would put both at tick 10.

The reader covers all three ordered pairs of distinct stations, comparing each downstream output with the **upstream paid record for that same shot**. It forecasts all **496 nonblank-arm bins per pair**, across four switch/clock settings, every original nine-tick joint-launch series, and both eleven-tick train series. Blanks calibrate the baselines and are excluded from the count. The paired counts overlap and are not independent statistical draws.

The full archived tails give a stricter check. For each train spacing the scalar account gets all 2,938 comparable bins for each individual launch right across the three pairs. It misses four bins on the joined arm and the same four on its reversed-order control. The first miss is at 62737's tick 79. Its blank pays once and no delayed hold is present; the actual receiver gets zero. The single joint-launch experiment already fails at 62751's tick 44. Agreement in the early windows cannot turn this detector model into a microscopic law.

**OW-29 and OW-30.** Two observed directions or time responses in the same stripe do not establish two transverse field currents when one delayed scalar and a saturating counter explain the observed signal. The stationary-filter exclusion uses the enrolled correspondence of clock ticks. It makes no claim about an independently calibrated common physical time, transverse bearings, or mass. A new delayed shot on an independently prepared opening where the far blank is still paying at tick 11 would distinguish the specific counter forecast from an always-zero source response. Check that rate on the blank and the first pulse on the new preparation before opening the second pulse's late record.

[Two-tick archive](../train.json.gz) · [Four-tick archive](../long_train.json.gz) · [Joint-launch archive](../wider.json.gz) · [Original reader](../read.py). Run `python3 -IBS read.py` in this directory, or pass the parent archive directory when using a scratch copy. The calculation adds no marks or funding to the native records.
