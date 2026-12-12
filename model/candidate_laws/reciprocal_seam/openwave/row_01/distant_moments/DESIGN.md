# Does an ordinary opening have a silent branch?

13 December 2026. Retrospective. The electric assignment and the
[single-service field tests](../../row_04/ordinary_signal/DESIGN.md)
are known. The proposed test uses the actual Level 1 sharp load
preparation and schedule, with all contacts, no engineered balance,
no conditional routing and no source information at the detector.
The archived electric shot itself is one outcome. Compute a follow-up
over the complete distribution and mark it separately.

* Start field propagation after the primary services. Use the existing
  52–56 station on the c2–c3 comparison, with the same ordering,
  local clock calibration and electric orientation on every copy.
  Keep every strict outcome. Compare matched copies carrying the same
  background through the same free wait with and without the writes.
  Count from the end of the primary services. Do not condition on any
  stock sign or charge. Take the earliest nonzero response to a unit
  impulse on any of the three sources, using geometry alone, plus the
  preceding count and next count. Determine the individual responses
  on the graph and test whether exactly one source contributes.
* With one source, infer its response from the first two moments
  assuming a fixed pair and equally likely products. Allow arbitrary
  real shares, gain and stationary noise. For varying splits test
  the first four moments against a nonnegative polynomial. Try an
  alternative with the same first three moments, a quarter split,
  halves, a drifting blank and an unresolved receiver. Establish
  what a finite meter could distinguish. If several sources arrive
  together report the overlap and test the assumption separately.
* The prior charged writer is the prediction under test. An independent
  explanation of the assignment would require a compulsory constraint
  on the receiver records with that writer left free. Trace the values
  all the way back to the operation generating the signal.

## Two arrivals

The pilot returned two arrivals at count 3 and all three at 4.
Retain this receiver. First test the identical independent-source
inference at 3 by taking sums of powers of the geometric gains.
Then drop all assumptions of equal source laws, fixed shares,
mixing weights or independence among the sources. Each count gives
one direction in three variables. Reconstruct all mixed moments up
to order four by homogeneous interpolation. Try the first 15 counts
beginning at 3, using 3, 6, 10, 15 rows for the respective orders.
If poorly conditioned, try a second set chosen on the gain matrix
alone by pivoting from counts 3 through 64, the published pulse
search window, and report the original conditioning too. No adaptive
choices using fitted charges. Keep the observer gain common through
the counts, allow arbitrary matched background laws at each count.
Check a mismatched blank and the price of finite resolution.

The absence of a signal through count 2 allows a simpler matched
blank for stationary backgrounds. Use terminal observations on separate
copies at 2 through 17. Validate the inversion using an exact asymmetric
background and deliberately correlated alternatives. Compute the noise
budget on deconvolved moments in common receiver units. Use the
endpoint polynomial test on fixed unknown gains and the half-sized
control even on the unsorted first arrival. Compare the raw shot.
