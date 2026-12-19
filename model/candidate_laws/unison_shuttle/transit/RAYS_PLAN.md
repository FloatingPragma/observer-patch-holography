# Can the fitted chart carry the charge seen leaving 0?

**1 · Scope.** Use the one [electric passage](TRAIL_PLAN.md)
starting at home 0 that resolves both comparisons. This selection
and the [waiting](WAIT_PLAN.md) scores are known. On 1020040
the positive sign goes from 0 at close 561 to 1019 at 750.
Freeze this extension before computing any intermediate ranges.
Use receiver 0's delivery, verified at 1279. There are 190 closes
on the path and 93 distinct homes. The earlier fit used closes
1–500 only. Keep all five station positions fixed from that fit.
Use both static charts (2D and 3D) and the growing 3D control.
The latter already misses 34 later comparisons across all
stations. Report that limitation separately on any local result.

**2a · Range observations.** At home $h$ visited at close $t$,
find the latest recorded close $l$ of each station from which
a path reaches that event. Also find the earliest recorded close
$f$ of the same station that this event can reach. Use the same
contacts and parallel ring paths as before, inside labels 1–900.
A home reaches itself at the same close. Verify the registers
by independent traversal. The survey contains contact paths,
with no assumption of actual signal emission.

**2b · Extension.** Assume the visited homes have fixed positions
in the chart, equal label rates, aligned origins, the same optical
map $T$, speed one and the previously fitted maximum wait $s=5$.
Test the same first-arrival hypothesis on the two directions at
each visited event. Put $d$ for its distance to that station.
Necessarily

$$
\max\{T(t-s)-T(l+1),T(f-s-1)-T(t)\}<d
\le\min\{T(t)-T(l),T(f)-T(t)\}.
$$

Indeed $l+1$ fails by $t$, and the return fails by $f-1$.
Collapse repeated visits by intersecting their bounds. Require
that the same sign can travel at strictly subluminal speed
between every consecutive pair of closes. Give exact integer
certificates for any successful fit. A short contradiction
from distance bounds suffices to exclude a chart. Numerical
failure alone is inconclusive. Compare with dropping the
motion constraints. This tests existence at sampled closes,
without identifying intermediate events, a unique trajectory,
the correct optical map, physical propagation or gravity.
