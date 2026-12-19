# Can the two instruments establish their relative report offset?

**2a · Observer measurements.** Use the [reflection panel](MIRROR.md).
Fix this additional test during simulation, before inspecting its
answers. The 64 earlier starts informed the four-report interval.
The final law has not been found.

Use all the available reports from the selected comparison to
settlement, with no 48-report cut. Retain the reflected difference
of electric readings at seams with distance at least seven. Use
four-report intervals with two spare reports on either side.
Compare the change in mean opening minus the four transfers with
the sum of the signed adjacent loop impulses in the same interval.
The loop instrument is the [central circulation reading](../../unison_loom/balance.py),
including its orientation and area factors. Use only delivered
meters. No calculated branch or hidden sign enters.

Build five instruments from the corresponding change of closing
readings minus transfers, shifted by −2 through +2 reports.
A close supplies a second measurement of the next opening.
The instruments use that alignment. For each of the five
instruments accumulate the products with the opening change
and with the loop impulses shifted by −2 through +2. Use the
exact conditional noise of each product including overlapping
intervals. Test a common linear relation in the conditional
means with these five loop coefficients.

At simultaneous 99% coverage across five two-sided normal
comparisons, check the unit response at zero shift. Cover all
real gains for each pure shift. For a nonnegative mixture with
unknown positive total gain g, bound the fraction away from
zero and the mean shift. Use the triangle inequality on the
meter noise after dividing by g. Optimize the resulting linear
constraints in the five fractions and 1/g. Retain a tie if the
data do not rule out a shift.

**2b · Scope.** This compares instruments on the distant field,
including its background. The pulse test separately asks if
those meters respond to the sign. A common response across
report addresses would give a relative registration of these
readings. A physical duration per report and a clock independent
of both instruments would still need evidence.
