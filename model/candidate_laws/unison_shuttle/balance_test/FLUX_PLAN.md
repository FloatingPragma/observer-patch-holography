# Did these same clocks see a change in flux while waiting?

**1 · Selection.** Use the [same pairs](PLAN.md), labels, receivers
and first-to-last intervals on each history. The earlier sign and
phase scores are known. Every appointment at the origin before
the final exchange write has zero local gain. Include the opening
of the exchange write. Retain one-turn waits with zero change.
No extra simulation. Keep the same groups.

**2a · Two measurements.** From each interval's first opening $f$
to each opening $r$ through its final exchange label predict the
central change $v_{er}$ on each incident edge. Use only the first
opening differences and preceding actual gains, with the link
calibration of the hand check. Keep each origin's incidence in
the sum. Use the same weight $v_{er}$ on the difference of actual
opening means $Y_r-Y_f$ and separately on the integrated change
from measured loop reports $-\sum_{k=f}^{r-1}BZ_k$. The incident
gains cancel. Both signals should give $\sum v^2$ on average.
Sum coefficients for each instrument address and label before
taking squared norms. Use Gaussian errors of variance 3 on openings
and 39/25 on the loop combination. Compute two-sided intervals at
1% across six histories, four groups and two meters. Check zero,
calibration, and the lower limit on the total squared change of
means by Cauchy–Schwarz. Constant electric offsets cancel.
Do not treat a calculated forecast as a third meter.

**2b · Same clocks.** At each free turn use
$V=\overline{v^2}/(1+\overline{v^2})$ with the mean over three
incident edges. This uses a predicted local change in squared
units of a single transfer. Both sign directions use their own
origin's readings. Compare the same clock law at $g=1,1/2,1/4,
-1/2,-1$, using $1-gV$ and the earlier settings. Test nominal
versus each multiplier both ways across six histories and four
groups using $\log(24000)$ at 1%. Also repeat the continuous
inversion of the [clock test](PLAN.md) with a separate allowance
across 24 groups. The instrument check concerns aggregate
change. It does not establish the exact forecast at every turn,
a source of conserved energy, or an identification with lapse.
