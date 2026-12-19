# Can receivers forecast one turn of a surface field?

**Homes 0 and 319 seal their forecasts after report 24.**
They must predict a loop reading half a cycle and a whole cycle
later without seeing a single later report. The comparison asks
whether the observed oscillation carries information beyond its
last value. The period is an estimate in report counts.

## 1 · Records and controls

Use 64 new Level 2 Collider preparations with seeds 1378093 to
1441093 in steps of 1000. Run Unison Spindle and its Loom control
to settlement. Verify both active deliveries and both laws.
Count the common field only once. The final law has not been found.
Retain short records, failed calibrations and missing endpoints.
The receivers mask the suffix of their deliveries after settlement.
The exercise tests prediction in the order of the origin reports.
It gives no independent measurement of elapsed time.

## 2a · Freeze the reader

Use the [Universes surface comparison](https://github.com/muellerberndt/universes/blob/edfb4e71782fc635ce5c522ee50b3e1c3c0300b3/tools/excitations.py)
for the projected loop, opening, closing and transaction readings.
Keep its layout, mode groups, scalar filter and grid of disturbance
variances and damping factors. Restrict every fit to the prefix.
For gain use the 23 consecutive differences wholly inside the prefix.
Smooth the real loop coefficient by the centred nine-report mean
with endpoints repeated within the prefix. Freeze its last nine
raw values' mean times the fitted gain for propagation. Reject a
nonpositive gain or coefficient and unresolved oscillatory periods.
Never read the stopping length to choose a cut, group or horizon.

Use each group's lowest frequency. Test groups with a period at
most 24 reports. Round both half and full periods upwards. From the
filter after close 24, predict the signed loop reading at each target
opening with the frozen coefficient. Use the chosen damping and no
future transfers for the primary forecast. The first hidden opening
is one report beyond the last visible one. Admit a separate subset
where the fitted damping time reaches a period. Report every start.

Use four comparisons at each horizon in both sets.

1. Clear the oscillation to zero.
2. Hold the last filtered loop estimate fixed at its value for the
   first hidden opening.
3. Reverse the sign of the filtered electric component before
   propagation and retain the loop component.
4. Disclose just the intervening transfers to both the carried and
   cleared forecasts. Keep every other parameter fixed. Compare
   these two forecasts separately. This measures conditional memory.

## 2b · What would distinguish a prediction?

Sum the reduction in squared error against each control. Carry
each contrast back to the original corner meters, combining all
modes scored at the same report before taking the squared norm.
Under the law's independent Gaussian detector model use a simultaneous
99% two-sided Bonferroni interval for these 16 contrasts. Condition
on the prefixes and the realized paths. Report how many starts
improve and how much the result changes on dropping any one start.
An empty contrast supplies no evidence.

Require improvement over all three blind controls at both horizons
for a resolved oscillation in a set. A benefit with subsequent
transfers disclosed alone would leave independent propagation open.
The test concerns a finite panel of surface measurements. A stable
species needs identity on other preparations and independent
measurements in the claimed continuum. A common order and a surface
period alone supply neither depth nor a source of focusing.
