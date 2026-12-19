# Can receiver 0 distinguish the later responses?

**2a · 2b** Additional test fixed after learning the six stopping
labels. The two preparations that changed the settlement length
are B15 and B109. Both changed an odd transfer. The two original
paths to A have opposite classifications in the contact order.
No scores or meter differences on these arms have yet been read.
The [first plan](PLAN.md) calls the sources signed. Only three,
B15, B110 and A101, have sharp hand signs.

Train a detector on receiver 0's two original templates for each
comparison. Use the mean of each incident opening pair and all four
channels on each incident ring. Omit the changed write. Keep labels
through the target close, then extend the end by 24, 64, 128, 256
and to 443. Also test the prefix strictly before the first changed
appointment or word there. No looking at signs, priorities, close
readings, stop time, receiver 1279's reports or copied packets
when applying this detector. The prefix selection uses recorded
appointments of the training arms.

Run four *new*, full paired-order settlements from the same starts
and settings. Use the native exchange option on the same edge
or the empty edge list. Following the exchange write refresh every
opening average and loop error with the built-in meter stream.
Use streams 167150 and 167151 for the B15 control and intervention,
1671090 and 1671091 for B109. Verify the unchanged contacts,
closings and signs within each setting against its own training run.
Verify both deliveries. Keep the delivered detector readings,
manifest, seals and full column digests of the fresh runs.

Let D = intervention minus control training template and M their
midpoint. Compute `(Y−M)·D / (sqrt(6) ||D||)` in each single fresh
record Y. The mean is ±`||D||/(2 sqrt(6))` under the stated common
training errors and fresh detectors. The unit error includes both
the common template noise and one held-out measurement. This
conditions on settings, gains and differences independent of
opening averages and ring noise, in ideal arithmetic. Give both
scores per window. Require opposite correct signs beyond five
errors on **both** new records. Mark norms below 1e-9 unresolved.
Scores share templates and windows. No independent trials claim.

This only identifies which trained preparation fits a single
receiver on this matched background. It cannot identify a source
in an unprepared universe, locate an exact wavefront or establish
a proper distance. Report the earliest timing constraint justified
by the fixed tests and separate it from state-free but paired
comparisons.
