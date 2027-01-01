# Can a return measured at the end of an intake transfer?

**2a and 2b · Level-indexed repair v0.1.** In the [mask 28 test](RELAY_PLAN.md)
the two registered bounded 202 returns matched. Changing priority everywhere
kept the two crossing credits while changing which U mark B read. Exploring
two local priority switches on this same mask suggested a new forecast.

Use rotation one, decreasing priority, bounded Level 202. Register U with
B. Keep all other readers fixed. At U either keep priority or interchange
B and W = (−1,2). At B either keep priority or interchange Z and U.
Use all four combinations. Test masks **19, 22 and 25** on the longer
settlements. Their original short A–B and C–B records are known. Mask 28
is a control for the method.

## Calibration and predictions

On the original short books identify an early B to Z return. B’s first
issue after credit c reaches Z at z. It returns at B credit c+1. Use
(c,z) = (3,4), (6,7), (12,12) for masks 19, 22 and 25 respectively.
For each add k = 24 and 36, setting r = c+6+k, s = z+5+k. For the
mask 28 control use (r,s) = (39,38) and (51,50).

* At U the B mark at receipt s−1 should be r, or r−3 with U switched.
  The mark at s should be **r** either way. B's issue after r should
  arrive on the first or second of this pair according to U's switch.
* At B the U mark at receipt r+2 should be s via Z, or s+2 directly
  with B switched. The mark at r+3 should be **s+2** either way.
  U issues after s+2 and Z after z+6+k. Their payments should occupy
  this pair in the indicated order.
* Check that the two pairs are consecutive receipts in their respective
  books. Keep the exact signed matches separate from the mark forecasts.
  Check the two collars and scan orders. Count each mismatch and test
  using the previous receipt in place of the second.

These are predictions about transferred counts. Clock periods, unstated
flight durations and the order of service on a computer have no role.
