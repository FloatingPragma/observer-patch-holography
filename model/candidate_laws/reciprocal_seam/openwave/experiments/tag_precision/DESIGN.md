# How much precision do the charged tags require?

Retrospective numerical audit, 12 December 2026, RER
`627056035fa8f207f4bed3b243a326d3582545d6`. A mixed run failed on the
mode sum. An isolated replay passed. A prior double precision scan already
found sensitivity to the last bit of the third tag at the second delay.
The original angles, assignment failures and possible drift in the last
decimal places are known. This audit adds no observations.

Use the [existing apparatus](../../row_10/charged_tags/DESIGN.md),
[fixed gates](../../row_10/charged_tags/PREREG.json),
[signed columns](../../row_10/charged_tags/columns.json) and
[deposited readings](../../row_10/charged_tags/readings.json). The
[original computation](../../row_10/charged_tags/measure.py) and
[independent overlap check](../../row_10/charged_tags/audit.py) motivate
the test. Import neither. The mounted manifest hashes for release
`20261203-electric-seams-v1` match the design on Level 1
(`af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`)
and Level 202 radius 3000
(`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`).

1. Recompute the equal delivery setting at zero winding. Use the source
   dimer, registered waits, two work analysers, probe successes and the
   seven recorded exchange columns. Keep each joint probability and
   independent arrival before conditioning. Retain zero deliveries.
2. Solve using only the first three same-tag probabilities per tag.
   Check positivity, both normalizations, real frame uniqueness,
   reserved joint probabilities, and agreement with the neutral work
   overlap. Require the original strict absolute tolerance of 10⁻¹⁰.
3. Compare the two banks of records at 60 and 90 decimal digits.
   Compare all 36 assignments to their stored angles in degrees and to
   the original diagnostic intervals. Count every threshold failure,
   even where its classification survives. A changed classification
   defeats stability. No physical identification follows from agreement.
4. Stress the prior sensitive datum by moving it one binary64 spacing
   above its high precision value. Hold the other eight readings and
   clock fixed. Repeat using only the rounded historical readings.
   Passing either test would weaken the corresponding precision warning.
   Neither perturbation diagnoses the cause of an individual failed run.
