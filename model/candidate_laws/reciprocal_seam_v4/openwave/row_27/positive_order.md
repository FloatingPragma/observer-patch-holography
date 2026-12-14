# How much can two neighbour clocks disagree if messages may wait?

**A and K cannot differ in rate by .02% under the stationary clock assumptions below.** Four recorded dependencies suffice. No missed dependency has to mean that light could not have arrived. With an extra size and exterior calibration, the same comparisons give a mass length below **.000048843** in K light ticks. Both zero and more than 99.9% of that ceiling fit the entire seven-station dependency order.

[Receipt](positive_order.json) · [Exact calculation](positive_order.py) · [Independent tests](test_positive_order.py) · [Stronger timing assumptions](threshold_clock.md) · [Testing those assumptions](shell_ray.md)

## Which readings enter?

Use the [seven histories](../slice202/ranges.md#which-records-are-compared) of the registered v4 primary, Level 202 radius 13,952, seed 2026120202, release `20261203-electric-seams-v1`, [manifest](../slice202/receipts/level202-r13952/manifest.json) SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. Each observer counts from its own home at zero. These are inclusive last certified entries.

| Station | Native offset | Last entry |
|---|---:|---:|
| Observer 0 | 1597151118 | 13952 |
| Its three suppliers | 1597151106, 1597151119, 1597151113 | 13951 each |
| A | 1565594273 | 10238 |
| H | 1565594284 | 10237 |
| K | 1565594275 | 10239 |

A is B in the original panel and the issuer address of [release/2 entry 18373](../row_26/gravity_index.md#the-decisive-example). K is an enrolled neighbour. Each records the other's initial reading by count one. The [previous-version rule](../../SPEC.md#protected-records) makes each subsequent entry depend on the other's preceding version while both are covered. This includes consultations even when no new origin from that neighbour wins. The [receipt theorem](../../../../../Lean/Geometry/ObserverReceiptShells.lean) and the certified prefixes establish these dependencies. No reading of private contents or later emission at the catalogue release is inferred.

## Two brackets from positive dependencies alone

For **scope 2b** test a stationary reconstruction of this shared history. Assume a static lapse N, stationary holders and one common proper duration per entry as in the [c6 interpretation](common_time.md#what-is-already-supplied). Use K's duration as unit and c = 1. Take K's comparison time to be j at entry j. Then A's entry j is at β + αj with α = N(K)/N(A). No common start is needed.

Assume a consulted version becomes available only at its commit and the dependent commit must allow at least the reciprocal optical travel time d between the two holders. Arbitrary additional nonnegative waiting is allowed. A precomputed substitute for a consultation could invalidate this premise. No conversion of a gap in the journal to a forbidden light path enters.

* K(0) precedes A(1), and A(10238) precedes K(10239). Thus 10237α + 2d ≤ 10239.
* A(0) precedes K(1), and K(10237) precedes A(10238). Thus 10236 + 2d ≤ 10238α.

These give 5118/5119 < α < 10239/10237 whenever d > 0. The [midpoint convention](common_time.md) with equal rates is compatible. The bound uses elapsed times across the two brackets. Equal proper ticks and the common static geometry remain calibrations. With unequal proper durations the bounded rate includes their ratio.

## Add a size comparison

Separately suppose A is at the centre of a static spherical source of areal radius R and K has areal radius at least 2R. Both radii and the total mass length μ are in units of light travel during one K proper tick. Require increasing areal radius, nonnegative enclosed geometric mass, positive nondecreasing lapse, no faster route than radial light and a [vacuum exterior](../row_26/gravity_index.md#two-conditional-bounds) to K with zero cosmological term. Put h = 2μ/R < 1 and Z = N(K)/N(R). Then

    1 ≤ Z ≤ α,      Z² ≥ (1−h/2)/(1−h),      d ≥ (Z+1)R.

Indeed proper radial length is at least the change in areal radius. Optical length in K units multiplies this by N(K)/N(r), at least Z inside and one outside. Consequently

    μ ≤ d (Z−1)/(2Z²−1) ≤ d(α−1) ≤ 2d(1−d)/10237 ≤ 1/20474.

The clock limit alone needs no radius. This additional ceiling uses K at twice the radius or farther, a different assumption and clock from the [observer 0 shell test](shell_order.md). The histories supply neither that placement nor a gravitational source normalization.

## Two controls for every consultation

Supply R = .24994 and put K at 2R. Use either flat space or a transparent static thin shell at R with h = .0003905, flat interior and vacuum exterior. The shell includes its supporting stress. Give all other enrolled holders distinct positions on the radial segment from A towards K inside R/2. For example keep A at zero and assign the others radius Rv/[2(v+1)] for distinct positive integer labels v. No minimum separation or channel capacity is imposed.

The common interior rate is Z = √[(1−h/2)/(1−h)] < 1 + 1/10238. Use comparison times j at K and Zj−1/2 elsewhere for these controls only. The radial optical length to K satisfies

    d = RZ + R√(1−h/2) ∫₁² dx/(1−h/x)
      ≤ RZ (1 + 1/√(1−h)) < .5.

Every interior exchange is shorter than one interior tick. From K(j) to an interior entry j+1 at least .5 ticks are available. From interior j to K(j+1) at least .5 are available through j = 10238. No later K entry can be required even via holders outside the panel. Subtract K's dependency thresholds from the seven terminal indices to obtain latest K indices 10223, 10223, 10223, 10223, 10237, 10235 and 10239 including K itself.

Keep the same enrolled inputs, home labels and tie rule. Deliver each preceding version in time and use it only at the prescribed update. Induction on version preserves all origin arrivals and supplier choices in the covered pasts, including reports from outside the seven. The tests independently count 2,910,648,918 ordered pairs on 86,526 panel entries. The physical cones permit more signals than the protocol uses. For instance A's home could reach K by K(0), but K consults it at K(1). The two controls therefore address the recorded dependencies without reproducing them as the entire optical order.

These supplied geometries give μ = 0 and .000048800785 respectively. The result concerns primary records. It gives no post-release field measurement **(2a)**, bent bearing or positive mass for the excitation. A source identification would require the [matched comparison](../row_26/weigh.md) and a link to the same clock and region.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$p.positive_order"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_positive_order"
~~~
