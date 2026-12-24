# Can an independent meter read the same turn?

**2a · After forecasting the loop, check it with electric meters.**
Use the same [64 bookings and forecasts](DESIGN.md). The design of
this extra comparison follows generation of the active Spindle
histories. It precedes grading the forecasts on that panel.
The final law has not been found.

The central [balance equation](../../unison_loom/balance.py)
predicts the same mean for a loop reading and for

$$
Y=(O-C+J)/(h k).
$$

Here $O$, $C$ and $J$ are the opening average, closing and signed
transfer projected on the same seam mode. In the coherently oriented
incidence matrix $B$, let $V$ solve $B^T B V = M V k^2$ with unit
area norm. Then the columns of $W=B V/k$ are orthonormal. The
force term in the seam change is $-h B M^{-1}$ times the oriented
corner signal. Its projection on $W$ is $-h k$ times the loop
projection. The receiver can thus estimate that projection without
the target loop meter. Only the grader uses the transfer at the
target report. This comparison assumes the calibrated balance and
the meter scale of Spindle.

Use the same four controls and the same two horizons in each set.
For this family use a separate simultaneous 99% interval. The two
electric readings have independent noise of variance three in
each seam projection. This gives variance $6/(h k)^2$ for the
second reader, with independent modes. In the Gaussian law the
opening sum is independent of the difference that decides the
transfers. Neither the closing noise nor the loop noise sets
those decisions. Condition on the paths, available endpoints
and prefix. Independently check agreement of the two readers on
the forecast contrast by adding their variances. Use a further
simultaneous 99% interval for those differences.

**2b · Scope.** Require the same sign and resolved improvement at
both meters for a replicated comparison. The shared prefix and
shared settlements give one set of preparations. This supplies
no additional observer, calibration of proper time or spatial axis.
