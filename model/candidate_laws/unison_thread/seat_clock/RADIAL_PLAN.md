# Can a single observer use variable proper intervals?

**2a · 2b.** The [common-rate test](PLAN.md) assumes one
moving and one waiting factor. Allow a different duration on
every step. Keep only comparisons of delivered closes against
receiver 0 and the recorded trajectories of the hands. A
central reconstruction can discard other appointment
comparisons. Determine what it predicts for the signs.

Use all hands in the same two [verified prefixes](packet.py),
including singles. Follow every measured exchange, continuing
the path across resets. At each close take p and f from the
[order sweeps](../seat_radar/README.md) through label 97.
Set P = p + a, F = f − 1 + b. Within each consecutive run of
k equal p on a path, space a evenly at j/(k+1) in path order.
Use equal f runs for b. Omit the axis itself when distributing
fractions and put its event exactly at P = F = t. Rank each
run within the sign window, stop at 65 or 63 as before. Use
only events with complete brackets. No outcome steers placement.

Compare each sign after a recorded reset with both endpoints
and all intervening closes complete. Test two descriptions.

* A straight radial leg takes √(ΔP ΔF) proper units.
* Allow transverse motion, retaining one free turn when feasible
  and the closest feasible duration otherwise. Account for both
  the minimum and maximum chord between radii. Verify that a
  continuous trajectory can realize the durations in a plane.
  The choices of angle and speed are supplied.

Forecast the actual signs using these durations for the free turns,
with pulse settings, transfers, detectors and link predictions
unchanged. Verify the changing-rate probabilities by independent
forward and backward readers to 1e−7. Use adverse padding at that
level. Compare each with the nominal unit-turn forecast. Require
log ratio above log(400) against a rival to reject it at nominal
1% family error for four retrospective tests. Report the case
count, gain from the transverse allowance and the expected ability
to distinguish each. An unresolved comparison cannot certify the
geometry. These are central charts. No equality of independent
events or incomparability between separate trajectories is imposed.

This is a retrospective follow-up. The earlier common-rate results
and some of the signs are known. Neither these durations nor their
forecasts have been evaluated. The [source setting](PULSE_PLAN.md)
is a separate experiment. Use the two ordinary histories only.
