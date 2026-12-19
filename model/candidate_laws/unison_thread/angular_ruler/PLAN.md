# A directional question on an actual reporting instrument

**2a · 2b.** Retrospective. Use the three full L3 starts in the
[ordinary 157 settlement](../compass/REPLAY.md) after close 22
including the opening immediately following that close. Use all
such openings through the last active write. Receiver 0 and 1279
must agree on every reading. Each origin counts one active write
as π/(6 log 3). The analysis happens at seal. No new draws,
settings in the dynamics, arm substitutions or settlements.

Use the [dipole readings](../compass/LATE.md) at the next opening.
Let X be the template from the preceding load change from the
initial loads. Let Y be the projection of the average of the two
edge readings. Work in the calibration with unit gain and
variance 3 per column. Compare two binary questions for any unit
direction d, always activated, on these very same reports.

1. Is d·Y positive?
2. Is d·Y/‖Y‖ above a fixed threshold for this reading? The
   threshold is twice the normal CDF minus one of a standardized
   residual measured at home 0, orthogonal to the three columns.
   Use the signed sum of opening averages at home 0, remove its
   measured load change, subtract its projection onto Y−X, and
   use the calibrated residual variance. This question is a
   supplied operation. It involves no new random numbers.

For each eligible label use n=X/‖X‖ and v the normalized component
of the first template perpendicular to n. Use labels with both
template norms above 0.000001 and projected component longer
than 0.000001 times the first template norm. Define the two
unit directions a,b by (n ± √3 v)/2. Retain a record of all
exclusions and check every numerical margin. Keep actual labels
in the outputs. Test both signs on the same projection axes.

* For raw signs S=sign(a)+sign(b)−sign(n) equals ±1. A
  conditional directional linear law requires it to be fair.
  Use the product of 1+S times its predicted Gaussian bias,
  meaning the single factor 1 + S·bias. Evaluate the same
  conditional-bias control on the second question using
  1 + S·bias/3 since S can then be ±3.
* On the second question use the n answer alone to test a
  direction-independent fair answer against the exact prediction
  derived from the measured template and calibrated meter.
  Require the same statistical check repeated at every label,
  with the prediction chosen before its answer.
* There are three one-sided product tests on each start. Compare
  each product to 900 for a total bound 0.01 under the specified
  conditional nulls. Include forecast counts and standardized
  differences descriptively. These records have earlier uses.
  Include the previously frozen low and high cost groups for
  the statistical radius comparison, never for selecting trials.

Derive the directional Fisher metric on the continuous calibrated
family. Identify which preparations exist in these records and
which extra comparisons would make this an optical ruler and a
Jacobi test. No fit of a sky or of gravity by assumption.
