# Can arbitrary clock conversions rescue fixed optical distances?

**1 · Same stations and same deliveries.** Keep the five homes
and the contact and corner convention of [the range test](RANGES_PLAN.md).
The separate thresholds at labels 100, 200, 300 and 400 are known.
Take all closes from 1 through 500 inclusive on each of the
four complete settlements. Compute the earliest threshold by
propagating latest labels from each of the five homes. Retain
every route wholly in this window. Count visits from home 0
separately. Check the paths in the second receiver's copy.

**2a · Clocks.** Let $T_i(n)$ be an arbitrary strictly increasing
function of each home's labels. No common increment, starting
offset, scale history or stationarity of the clock is assumed.
If every threshold is the first direct arrival with fixed
directed optical delays $d_{ij}>0$, a hit from $(i,n)$ to $(j,m)$
has $T_j(m)-T_i(n)\ge d_{ij}$ and a miss has a strict upper
bound by the same $d_{ij}$. A sequence of hits therefore
takes at least the sum of its delays. A sequence of misses
takes strictly less. The latter is a sum of inequalities,
not a possible trip.

**2b · Tests.** Use ordered triples of different stations.
Start the two comparisons from the same close.

* Allow arbitrary directed delays. Compare hits on
  $i,j,i,k,i$ to misses on $i,k,i,j,i$. Use the earliest
  hit at each step on the first route and the close immediately
  before the first hit at each step on the second. The two
  sums of directed delays are identical.
* If delays are also reciprocal, compare hits on $i,j,k,i$
  to misses on $i,k,j,i$.

Keep all starting closes 1 through 400, subject to complete
windows. Report the count of comparisons and of distinct
starting closes that violate each bound. Save the first
witness at 0 when available, otherwise the first anywhere.
An equal or later final label on the miss side is a strict
contradiction. Also test one extra write of slack per miss by
moving to the close two before the threshold, repeating the
calculation with the shifted intermediate starts. These are
finite existence tests. Overlapping witnesses are not
independent. No conclusion applies to clocks on moving
stations with time-dependent delays, missed light signals
or processing delays outside the stated allowance.
