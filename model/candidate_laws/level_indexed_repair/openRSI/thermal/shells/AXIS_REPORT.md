# Can one light front explain both arrivals?

**2b · OW-27.** At 3633 on setting 6, X can get a message to Y **before** Y receives the marked payment being studied. Y makes an issue between them. The two named detections cannot be points of one leading light front if that local interval has positive proper duration and the payment from X is causal. This is a test of signal identity and timing. It provides no gravitational bending angle.

[Forecast](AXIS_REPORT_PLAN.md) · [Native acquisition](acquire_axis_report.py) · [Signed records](axis_report.json.bz2) · [Replay](axis_report.py) · [What a single front would imply](FRONT_AXIS.md)

## Four reports of two detections

Use the [6046 clock](PILOT_REPORT.md) at budget 216. Keep X = 3070 and Y = 2899. On the preparation without reporting grants, stop each on the first new receipt carrying bit 16. Check the same signed prefixes against the [earlier experiment](RETURN_DIFFERENCE.md). On fresh copies send a report from one stop, directly or through the other station. Each relay acts on its first receipt from the previous station carrying bit 16. The replay checks the matching issue and receipt by directed ordinal and tests whether each paid relay actually received that copy before forwarding.

| Purchase | Setting | X direct | Y direct | X through Y | Y through X |
|---|---|---:|---:|---:|---:|
| 4230 | 6 | 25 | 29 | **28** | 27 |
| 3633 | 6 | 24 | 29 | **27** | 27 |
| 1350 | 10 | 25 | 26 | rejected | **24** |

The table shows the decisive comparisons in pilot marks. All twelve direct pairs agree with the forecast. Of 48 reports per priority, 47 have the intended chain. At 1350 setting 10 a marked payment had **already left Y for 3072** before the X report arrived at Y. The detector reads 26 instead of 28. Counting that earlier bit as X's report gives a false result. Both priorities reproduce the rejection. The reverse comparison in the last column is intact.

## Two checks using the pilot

1. **Hold the setting fixed.** Suppose Y's direct report and the report through Y preserve order from the stop at Y to 6046 on the two preparations. If the original detections were on one leading front, a causal message from X could arrive at Y at the earliest at Y's stop. It could never overtake it. Instead it beats Y's direct report by one mark on 4230 and two on 3633. For 1350 the opposite comparison fails by one. At 3633 a difference of two requires at least two marks of differential timing error to restore the inequality, or at least one per date under a common independent error bound.
2. **Compare settings.** At 4230 and 3633 the X date on 6 equals that on 8, but the Y date is later by one and two marks respectively. On 8 the [direct causal arrow](FRONT_AXIS.md) from X to Y would already saturate the largest permitted lag for a common static optical baseline. A later Y date on 6 violates that bound. This survives separate strictly increasing date conversions that transfer across settings. It assumes equal dates map to equal stop times. Unresolved times within one mark could break that assumption.

## One book without transferring dates

The direct X report on setting 6 also sends an ordinary payment to Y. At Y identify the original marked input by its sender **2730**, even after an additional message arrived. The replay follows every preceding receipt back to its matched issue. The entire signed causal past of 2730's issue, including the relevant earlier local grants, agrees with the control. X's new report is outside that past. The corresponding check on 1350 setting 10 uses Y as reporter and 3249 as the sender to X.

| Purchase and setting | Receiver | Earlier marked sender | Original marked sender | Receipt counts between dates, ordinary / reverse |
|---|---|---|---|---|
| 4230, 6 | 2899 | 3070 | 2730 | 1 / 2 |
| 3633, 6 | 2899 | 3070 | 2730 | 2 / 3 |
| 1350, 10 | 3070 | 2899 | 3249 | 2 / 1 |

In each case an issue at the receiver separates the two receipts at either priority. On this **one intervened copy**, the earlier stop at the reporter can influence the later named detection with time to spare if the intervening local interval has positive duration. The first receipt of the bit at the receiver has changed. Extending the conclusion to the experiment without a report requires evidence that the intervention leaves the propagation of the original signal unchanged. Matching the sender's past alone cannot establish that.

Run `python3 -IBS axis_report.py` for the checks and `python3 -IB acquire_axis_report.py` with the native dependencies for both traversals.
