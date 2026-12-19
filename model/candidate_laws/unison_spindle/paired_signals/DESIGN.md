# What does the same detector read on a repeat?

Use the 128 saved L2 settlements for the [return clock](../return_clock/README.md)
and [joint pulse](../joint_port/README.md). Both instruments leave
the reference law's field records unchanged. Use only those shared
records. Test this identity again on the selected runs. This is a
retrospective design. Counts of available pairs in the joint sample
have been examined. No additional forward settlement is required.

* Both receivers 0 and 319 must verify their deliveries. Select on
  transfers and opening contrasts alone, before reading any loop
  answer. Use the [compensated decisions](../../unison_loom/LATE_SIGNAL.md)
  on the induced matching, from the second write through 128 or stop.
* Keep the first two eligible decisions on the same contact at least
  32 labels apart with 32 following reports each. Choose earliest
  second decision, then earliest first, then lowest contact.
  Use at most one pair per sphere. Keep exclusions. Require both
  opposing decisions to preserve every other transfer, stopping flags
  and pair selection. Check both legal repair orders.
* Predict the next 32 loop reports under both choices. Withhold the
  actual choice until both forecasts have been made. On the repeat
  allow the earlier choice to be known. Use the signed component
  perpendicular to the common prediction as in the
  [Spindle survey](../SPREAD_TIME.md). Keep a perpendicular control.
  No measured amplitude, onset or sign is filled in from a forecast.
* At both launches take exactly the same loops at one to three
  corner edges from the contact and the same loops at seven or more.
  These are incidence classes. Compare the two separately. Use the
  whole window including early noise. Test recovery of each hidden
  bit from the signed sum, with ties against recovery. Pool detector
  sums over runs and bound the centroid of the expected projected
  signal allowing an unknown amplitude for each of the four groups.
  Use a two-sided normal test at 0.001 per centroid. Keep disjoint
  intervals and unbounded results. Form outer bounds on the change
  in the far minus near centroid between sends.
* A later increase would establish a drift in these response times.
  A distance interpretation needs calibrated clocks, local delays
  and signal propagation. A common shift of either time origin
  cancels from the difference between the two detector classes.
  A change in the incoming wave shape could move its centroid
  while its first arrival stays unchanged.

## Longer comparison after the first result

The [first reading](pairs.json) recovers both decisions on the
near loops in 19 pairs. Neither distant response has a bounded
centroid. Reopen the same addresses for another 16 measurements
when the active history permits. Keep the 13 pairs whose second
decision has 48 later reports. Allow measurements beyond label
128 for this follow-up. Keep the original cap on choosing the pair.

For each send disclose the other bit and keep the tested one
hidden. Score the final 16 labels separately. Also report the
centroid on all 48. The two extended windows may share measurements.
Give marginal intervals with the same risk and combine by outer
bounds. The tail windows at lags 33–48 are disjoint from one another.
The measurements can overlap the earlier study and cannot provide
an independent replication. This tests timing on the same loops
over a longer window.

## Independent check on reference Spindle

Use the selection and 48-report comparison at commit 0fbf9e20e
without changing either after reading any new outcome. Test
L2-266093 through L2-425093 by thousands with both reference
Spindle and Loom on the pinned Collider. Compare the delivered
fields, count them once and keep every inclusion and exclusion.
Report the four sign tests, orthogonal controls, centroid sets and
the resulting outer bound on the change. Use the same 0.001 risk
per fixed test. A distant response can be decoded even if timing
cannot be resolved.

Also test the timing **within** spheres. For each of the two sends
take the near and far sums A and their lag moments M in that
sphere alone. Count strictly positive values of
A(near) M(far) − M(near) A(far). Under the null that the two
expected rows are collinear on every sphere the sign is fair.
After whitening the two coordinates the rows have independent
spherical Gaussian errors. Reflection in their common mean line
reverses the sign and preserves their joint law. Use the upper
fair binomial tail separately on each send. This extra check was
chosen after seeing the pooled results on the earlier instruments
and before reading the new detectors.
