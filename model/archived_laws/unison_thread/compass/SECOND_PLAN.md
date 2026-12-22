# Does an independent set of closing meters see the change?

**2a · 2b.** Use the same three L3 histories, clocks and
[late quartiles](LATE_PLAN.md). Freeze the comparisons before
extracting these closing readings. The earlier study used the
next opening averages. The closing readings can affect later
appointments. Use a closing reading only on an edge whose two
final loads are equal, so its value has zero coefficient in
the [next priority](../../unison_shuttle/law.py). Keep the other
edges out of the first question.

1. Use just those closing meters on the three gradient templates,
   restricting each template to the allowed edges. Whiten its
   three-dimensional covariance on each close. Compare **restricted**
   group powers at high and low. This can include other angular
   components. It is independent of the earlier opening noise
   conditional on the measured trajectories. Compare also with
   the matching next openings on the same restricted geometry.
2. Replace the omitted edges with their next opening averages.
   This recovers a full dipole instrument with variance three
   per component. It shares those edge readings with the earlier
   comparison. Repeat its group bounds and complement penalty.
   Give the share of shared dipole noise.
3. Test closing minus opening agreement on the restricted modes
   and examine the varying vector on the complete hybrid window.
   Keep both failures and successes.

Use tail probability 0.0001 per noncentral endpoint or agreement
tail, no more than 24 per start. State the calibrated zero. This
is a comparison of two instruments on the same settlements. No
new independent universe or physical area is supplied.
