# Can fixed clock offsets save the face centres?

20 December 2026, before acquisition. The [angle experiment](CLOCK_PLAN.md)
can be fitted at R=0.1 with the same regular ball if the near
turnaround is at about 0.095 periods and the opposite one at one.
Test the offsets with a closed loop. Keep fixed wall rates but
allow each home an arbitrary time origin shared across preparations.

## 1 · One more path

Use the [same apparatus](clock_runs.py), 1 vacant and 9 double.
On writes 2 through 5 request paths 1 → 0, 0 → 1 → 5, 5 → 1 → 0,
0 → 1. The positions at closes therefore include a round trip
between 0 and 5 inside the visit to 0. Give the first edge on each
path a closing error of magnitude 12 in its favour on the previous
write. Verify every gain. The law chooses the order, turns and
signs. Keep every trial through full settlement and check both
service orders and all 20 receivers.

## 2a · Independent reading

Use 22 bisections for each opposed phase at the same terminal
detector at 9 on write 9, with the same full port turns and
reference π/(6 ln 3) per active origin write. Predict a zero cosine
again, despite the extra contacts. Compare directly to the earlier
trip to 0 within three nominal periods of rotation difference.
Matched preparation and stationary time after return leave the
proper duration of 0 to 5 and back minus two. The new data comprise
44 complete L0 settlements. Also retain the old comparisons to
waiting. Test sensitivity to a changed duration.

## 2b · Geometry before looking

Assume the same fixed face centres, one wall period between
successive closes at each home, a single phase offset for each
station and matched clock calibration. Require the maximum proper
time on each of the three short round trips for the given endpoints
and times, allowing impulses at closes. The intermediate contacts
within a write carry no additional geometric waypoint constraint.
The far trip only needs to be causal.

Test the entire family in the earlier plan. At k ≤ 2.75 an upper
bound from minimizing the quadratic action for opposite travel
should force a deficit. At k ≥ 2.75 use the minimizing curves of
that action at 2.75 as trials for the three nearer pairs. Expect a
strict gain for either adjacent pair at absolute offset ≤ 0.6,
and for 0 to 5 at absolute offset ≤ 0.4. If both adjacent offsets
exceed 0.6, causality forces them to have the same sign relative
to 1, then the third offset is below 0.4. Bound the remaining radii.
Do not extrapolate this test to unknown placements, forced paths
or varying offsets.
