# What can three observers calibrate without synchronizing their clocks?

On the donor-formed …788043 flight, X can use one turn of its own motor as its unit. Y and Z each keep an unknown positive period and their own origin. If the clocks repeat on restored copies and assign the same phase to identical local histories, the records already put Y’s period between **½ and 1½ X turns**. This bound needs only the order of the local records and identified transfers. No signal speed or work distance enters it.

| Additional relationship tested | Allowed or required by the records, in X turns |
|---|---|
| Each surveyed edge has its own repeatable, reciprocal transit duration | ¼ < Z’s period < 3 |
| In addition, both transits have one speed on the ruler bought during the free flight | 0.334 < Z’s period < 3. The **exact attainable interval** for the X→Y transit is (0, ½). |

These period inequalities are certified necessary bounds. The exact transit interval means that every positive value below half a turn occurs in a complete calibration of the ten programmes. With squared work lengths 192/288 on XY and 191/288 on YZ, the common speed on that fixed ruler must exceed $2\sqrt{2/3}$ work-length units per X turn. Every larger value fits. This gives a measured restriction on this speed, while leaving its value and the conversion to metres or seconds undetermined.

For the Y bound, follow the signed paths connecting the third marks and then the fifth marks. They put Y₃ strictly between X₃ and X₄, and Y₅ strictly between X₅ and X₆. Two periods at Y therefore last longer than one X turn and less than three. X and Y need no common starting time for this subtraction.

### How the upper limit is measured

Consider the two independently purchased reciprocal XY probes. In one history X sends after its fourth motor mark, and Y receives before its fourth. In the other Y sends after its fourth, and X receives before its fifth. Each observer can match the phase of its own fourth mark on the restored trials. Adding the two strict comparisons cancels the unknown origin at Y. They place two transits inside one X period. If each transit lasts $d$, then $2d<1$. This argument allows the two Y prefixes *at* its fourth mark to differ; their common phase is the hypothesis that the motor repeats across these programmes. The [complete signed programmes](../../../leg_times/witness/README.md) also include the original free flight, the idle control and the repowered relay with zero, one or six units.

### Does one optical speed determine the sign of the acceleration?

Two accounts have identical motor periods, identical origins, the same X issue and Y receipt, and the **same** optical speed. Set the first transit to ⅛ of X’s period. On the fixed measured ruler the second transit then lasts $\sqrt{191/192}/8$. The second positional interval begins when Y receives, so it includes Y’s wait as well as the next transit. A wait of $(5/4-\sqrt{191/192})/8$ gives a positional duration ratio of 1.25. A wait of $(2-\sqrt{191/192})/8$ gives 2. The [mounted work prices](../README.md) put the speed-change threshold at 1.7144. The first account speeds up inward and the second slows down inward. Every ticket, motor mark and receipt order permits both.

The common-speed hypothesis in this comparison uses the **free-flight work length** for a given edge throughout the restored programmes, including the separately funded radar. A [held purchase during the radar pulses](../radar_prices/README.md) resolves that question. At identical endpoint histories the free XY price is 192/288 squared and the six-grant XY price is 190/288. On YZ the fresh one- and six-grant prices are 191/288 and 190/288. Repricing separately in each programme rules out one common speed under the same repeatable phase hypothesis. A [budget-matched survey at fourteen receipts](../radar_prices/equal_budget/common/CLOCKS.md) subsequently reproduced both edge lengths across all six echo programmes and the free flight. These bounds describe the stated apparatus and clock graduations. Giving them the meaning of a freely propagating light signal or a physical proper length requires further measurements.

### Check the limits

The [independent reader](read.py) rebuilds the two mounted prices and 2,355 relations over 1,205 local events, clock origins and shared prefixes. Its [certificate](calibration.json) lists positive combinations of those inequalities in which all unknown event dates cancel. At least one strict inequality contributes to each bound. No numerical optimizer is needed for verification.

For existence, enclose the irrational length ratio strictly between 997/1000 and 998/1000. The reader constructs complete rational event dates at both ratios. Linear interpolation gives exact dates at the measured ratio. At transit 0 and ½ it checks limiting assignments with non-strict chronology. Interpolating each limit with a strictly feasible interior solution gives every intermediate positive transit and preserves strict chronology. Only the interior assignments describe permitted timelines.

Run `python3 -ISB read.py` to verify the measured restrictions and both speed histories. Run `python -IB solve.py` with SciPy to rediscover the bounds from the journals. [Prospective test](PLAN.md)
