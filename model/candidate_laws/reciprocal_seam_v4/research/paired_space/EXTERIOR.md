# What reaches observers 403 and 489?

**In the archive, every one of the 5,107 outside receivers sees reports from 481 and 480 arrive in the same productive record through the same supplier.** The two reports have different origin labels. Their arrival, incoming port and original value coincide. Observer 483 distinguishes the suppliers by two local ports before the reports leave the group.

[Archived comparison](exterior.json) · [Archive reader](exterior.py) · [Tests](test_readings.py) · [Prediction from the common exit](../../openwave/row_27/survey_access.md) · [Prepared colour echoes](GUIDE.md)

## 2b · An order comparison on the original journals

Use Level 4, seed 2026120113 of `20261203-electric-seams-v1`. The [manifest and archive checks](README.md#registration-and-replay) bind this reading to the original registration. Read the productive journal of each receiver through its final productive version. Use the receiver's own version zero for its home. For each sender j match the original report (j,0) to the receiver's first record containing it. Preserve its value and its selected supplier. A different observer's receipt of that same home report is a distinct event.

For every outside receiver in the component, subtract its first version for origin 483 from each of its six first versions. In order 288, 291, 290, 481, 483, 480 the result is exactly (4,3,2,1,0,1). All six use the same incoming port at that receiver. The archive reader checks each of 40,896 nonlocal tags for the eight selected origins against its primary value, enrolled supplier and the supplier's record one version earlier. These version numbers are exact integers. They measure journal order. No proper time calibration is inferred.

| Receiver | Tip | 291 | 481 | 480 | 401 | 494 | Supplier for all five |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 403 | 90 | 6 | 4 | 4 | 1 | 3 | 401 |
| 489 | 88 | 6 | 4 | 4 | 3 | 1 | 494 |
| 0 | 95 | 32 | 30 | 30 | 27 | 29 | 256 |

Take the difference of the two arrivals at 403 and subtract the corresponding difference at 489. The forecast for 291 and 481 is zero, as observed. The same instrument gives −4 for the external controls 401 and 494. This controls the ability to resolve a branch by relative arrival order. The [finite identity](PairedSpace.lean) explains the cancellation whenever a common exit contributes an additive delay. The recorded equality is measured here independently of that interpretation.

**What the control does not establish.** The home records have no experimental colour replacements. The 483 exit comparison and the [later source comparison](GUIDE.md) use the same registration with different preparations. The archived order cannot measure a gravity-induced change of proper time. A repeat with a local clock standard during both signed releases would address a different premise.

## Why a branch is insufficient for three spatial axes

At 483 the original reports of 481, 480 and 482 all arrive at version 1. Each leaf receives both other leaves at version 2. Suppose these numbers themselves were Euclidean distances. The three unit vectors from 483 would have pairwise inner products −1. Their Gram matrix has eigenvalues −1,2,2, impossible in any Euclidean dimension.

There is a quantitative limit. For three displacement vectors u,v,w the sum of squared pair distances equals three times the sum of squared lengths minus |u+v+w|². This is the [component inequality](PairedSpace.lean) summed over coordinates. If every assigned length can change by at most ε < 1, one needs

    3(2−ε)² ≤ 9(1+ε)².

Consequently ε ≥ (2−√3)/(1+√3), about .0981. An equilateral triangle about the centre attains this lower bound.

The same six arrival thresholds can instead be understood as the first integer bins covering travel times. Assume stationary receivers, simultaneous homes, a common tick size and unit speed for this control. Three coplanar unit vectors 120 degrees apart give leaf distances √3. Three mutually perpendicular unit vectors give √2. Both round up to 2. In one dimension three points in [−1,1] cannot all be separated by more than one. Thus **two directions suffice and one fails for this choice of clock assumptions**, while a three-dimensional placement gives identical thresholds. This comparison concerns only these six thresholds. It makes no claim about the dimension required by a fit of the complete histories.

**A discriminating measurement.** Under those calibrations compare a properly timed leaf-to-leaf pulse with a direct centre-to-leaf pulse. A dimensionless ratio with absolute error below (√3−√2)/2 separates the two displayed alternatives. A delay due to forwarding via 483 would invalidate that direct propagation assumption. A feasible alternative is to calibrate local bearings on distinct incoming ports and compare their three pairwise cosines. Port identity alone gives no angle.

