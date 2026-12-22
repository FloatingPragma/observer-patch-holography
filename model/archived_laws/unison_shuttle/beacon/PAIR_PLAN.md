# Can a measured charge path and circulation coexist?

**1 · Same records.** Use all eight [station passages](../transit/CARRIERS.md)
on the first four L3 deliveries. Those path tests, the late
numerical failure and the [early circulation](BALANCE.md) are
known. This is a retrospective check. Take exactly the closes
$n$ through $m$ of each passage and for each close $s$ take its
next opening, including $m+1$. Home 0 reads at seal. Check the
same reports at 1279. Align the origin labels, one active write
$\pi/(6\log 3)$. Use no numerical integration of the field.

**2a · Three contrasts on these openings.** Orient each
edge from lower to higher home. Let $A$ be the signed edge
by ring matrix and $D$ the home by edge divergence with the
plus sign at the lower home. Check $DA=0$.

1. At each close put the passage sign on the occupied home
   and zero elsewhere. For each home multiply by the number
   of closes and subtract its sum over those closes. Take
   differences between the endpoints of each edge. Apply
   these integer weights to the next opening means. Test
   against zero and the prediction from the recorded charges.
   Compare to the time average at the same homes, including
   occupied periods. This differs from a baseline on selected
   quiet closes outside the trip.
2. For $s=n+1,\ldots,m$ use all rings on which every
   participating home had zero transfers in every contact of
   $s$. Form the measured $Z=(2\Im X_3-3\Im X_2)/5$ on each
   retained ring of length $r$. Use $u=-\mathrm{round}(2048 Z/r)$,
   and zero on the others. Compare $Au$ with the change
   between the openings at $s$ and $s+1$. Fold the difference
   onto the opening weights before computing the error. Check
   zero divergence and zero sum in time exactly. Test for
   positive response against zero, with sign fixed by the
   [electric balance](../../unison_loom/BALANCE.md).
3. Repeat 2 within the set of rings incident to any home
   visited during the passage. This is a retrospective
   restriction in space. The path can be elsewhere at $s$.

Require exact orthogonality of the path weights to each
circulation. Condition on the preparation, opening differences,
steering errors and measured loop readings. Use independent
opening errors of variance 3. For all eight passages use a total
error allowance 0.01 for 32 two-sided tests. Include null
directions and disagreements. Report any effect of including
the earlier 28 station and path tests in the same budget.

**2b · Bound on the same sample set.** Subtract arbitrary fixed
edge offsets. For each positive lower contrast $L$ report
$L^2/B$ where $B$ is the sum of squared weights. Add the path
and **one** orthogonal circulation bound only. With the
[additional physical assumptions](../propagation/FOCUS.md),
multiply by $2/3$ for a lower bound on the area-weighted
six-direction focusing in units of $\kappa e^2$. The signal
can involve other sources. The test cannot attribute a
gravitational response to the tracked charge.
