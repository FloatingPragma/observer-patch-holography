# Does any one fractional radius transfer?

**2a · 2b.** The [157 series](../compass/README.md) ruled against
the frozen radius 0.871. We then asked whether another single
fraction works across levels and both series. The following
comparisons use previously inspected records. The two pools overlap.
No second confirmation or physical distance follows.

Keep the [same shell family](README.md), separate angular operators
at L2 and L3, and one radius fraction across the specified pool.
Receiver 0 at seal uses the shared first 22 active labels or up to
consent, with $\pi/(6\log 3)$ per active origin write. Include every
previously selected detector once. The 157 series has 323 L3 and
231 L2 signs. Adding the 156 series gives 898 in total.

The score is the sum of natural log likelihood ratios for the
observed signs, total response over shell response, with $10^{-7}$
adverse padding on each probability. Use $\log(200)=5.29832\ldots$
as the comparison threshold for a common fraction. **Unit** fixes
the gain to one. **Meter** uses the gain from the opening averages
on each start. The first row changes both calibration and radial
sampling. The two matched comparisons isolate the sampling choice.

| Total / shell | 157 outer set | 157 score at 0.84 | Combined score at 0.84 | Combined minimum over [0,1] |
|---|---|---:|---:|---|
| Unit / meter | [0.81962, 0.84482] | 4.464 | 16.105 | [15.835, 15.852] |
| Meter / meter | [0.81868, 0.84540] | 4.313 | 16.584 | [16.315, 16.332] |
| Unit / unit | [0.81361, 0.84831] | 3.340 | 14.352 | [13.164, 13.180] |

Every combined minimum exceeds the threshold. The illustrative
fraction 0.84 survives in each 157 pool calculation. Its unit / meter
score decomposes into 2.249 at L3 and 2.216 at L2 on that series.
On 156 alone it gives 9.063 at L3 and 2.577 at L2. See the
[panel results](pooled.json) for all retained intervals including
disconnected sets. Choosing 0.84 after inspecting the data makes it
unsuitable as a new prediction on these records.

## Independent enclosure

[The calculation](pooled.py) sums oriented crossing phases from
[seam impulses](verify.py) and recovers the detector's constant,
cosine and sine coefficients by evaluating the conditional response
at offsets $0,\pi,\pi/2$. These are calculated probabilities.
Only the delivered sign supplies the observed outcome.

Each observed-answer probability has form
$b+\Re(z e^{i\theta})$ with $\theta=\sum_j c_j s^{k_j}$,
$k_j=\nu_j-1\ge0$. On a positive interval each derivative
$k_j s^{k_j-1}$ lies between its endpoint values. Sum these
intervals with signed coefficients, then multiply their maximum
absolute sum by half the width to bound the phase deviation $B$
from the midpoint. At zero use the sum of absolute coefficients
times the full monotone variations of the powers. At midpoint
phase $\theta_m$ the probability error is at most

$$
\min(2|z|,|\Im(z e^{i\theta_m})|B+|z|B^2/2).
$$

This follows by Taylor expansion in the phase. Intersect with
$[0,1]$, add log bounds at the **same** radius interval across
panels and allow a further $10^{-7}$ guard on the sum. Bisect
uncertain intervals through depth 17. Where all radii fail, also
refine potential minima to bound the lowest score. The inequalities
use exact arithmetic. [Numerical checks](test_pooled.py) compare
with the original phase calculation and the frozen scores. Formal
roundoff control is open.

Run from the repository root with the [earlier](../passage/REPLAY.md)
and [later](../compass/README.md) verified exports.

~~~sh
python -m model.candidate_laws.unison_thread.shell.pooled
python -m pytest -q model/candidate_laws/unison_thread/shell
~~~
