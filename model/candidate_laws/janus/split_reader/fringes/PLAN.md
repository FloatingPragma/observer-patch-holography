# Can an ordinary Janus patch supply two clock frequencies?

**Janus v1 · 2a and 2b.** Use the [three turn classes](../../MODULAR.md) and the [operational qubit](../../MEASUREMENTS.md). Test which hypotheses of the [two-frequency theorem](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/TwoFrequencyClock.lean#L63) they can supply. The final law remains open.

## Preparation and information

Run the [pinned Collider](../books.mjs) on 2,048 ordinary 80-home spheres, seeds 49500000 through 49502047, without interventions. Require the complete final collections at homes 0 and 79 to agree. Check every settlement against the Python law. Count the reports of each author once. Use the existing [direction table](../forecast.json). For each author let $p,v,r$ be the signed directions on its three pages. Retain the first direction and one bit, the sign of $p\cdot v$. Set aside the remaining information on the middle page. This is a choice of reader.

## Predictions fixed before the new releases

* In each group predict the mean $p\cdot v$ from the ordinary law. Writing $g=1/\sqrt5$, use $(3+\sqrt5)/(7+\sqrt5)$ and $-g$ in positive and negative order. Independently estimate the same two means from the last verdict, first on requests parallel to $p$ and then using all oblique requests. For last question $q$ and verdict $w$, use $w\,\operatorname{sign}(p\cdot q)$ with expected mean equal to the group's prediction times 1 or $g$. Compare with hiding the bit and with a flat reference.
* Measure $p\cdot r$ by group. Predict one third of the original mean. Test also the rival that the last reset merely advances the modular clock by any amount, which would conserve the longitudinal reading.
* Keep the middle azimuth for a separate experiment on each oblique class. In the plane perpendicular to $p$ use the projection of $v$ normalized as first axis and its positive quarter turn as second. Fix orientation by the [triple convention](../TURN_PLAN.md). Project the signed last answer onto those axes and divide by $\sqrt{1-g^2}$. Both scores are bounded by one. Predict means $(1/3,0)$ in both classes. A reader retaining only the sign of the middle projection predicts zero transverse memory on an independent test of its azimuth.

For these twelve bounded means use two-sided Hoeffding half-widths $\sqrt{2\log(480)/n}$, simultaneously at least 95 percent conditional on each individual group size under independent author and release draws. The replay itself is deterministic. The two collecting homes do not double the sample size. Exact identities will use the probability law, not fitted gaps. Do not equate rotating an analysis axis with dynamics on the patch.
