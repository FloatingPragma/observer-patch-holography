# Can all three pairs of a relay share one flat calibration?

**At least one pair must span 1.183 ticks of direct travel** if the four stations keep one Euclidean placement and each pair passes the stated reply timing test. This exceeds the conditional upper bound of 1.022 ticks from the zero area offset. The clock origins may change freely between placements of the apparatus. The crucial extra information is the stability of the stations' distances.

[Simulation and certificate](star_placement.py) · [Receipt](star_placement.json) · [Tests](test_star_placement.py) · [Two replies](both_replies.md) · [Pressure and clocks](dominant_rim.md)

## 2a · Three simulated follow-ups on Level 4

The [source check](../rest_reference/step.py) verifies the local archive of release `20261203-electric-seams-v1`, seed 2026120113, against the pinned archive digest. The receipt includes that digest and the Level 4 manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Holder 483 has exactly three neighbours. Its contacts with 481, 480 and 482 are bridges with priorities 1, 2 and 3 in this order. The bridge from 481 to 290 has priority 24.

On fresh copies enrol each pair of arms separately, with the earlier arm A and later arm B. Supply the [three-colour preparations](patch_charge.md) in order (B leaf, 483, A leaf). Hold a lower at 290 and the unused leaf vacant. The settled archive at (483,481,480,482,290) had charges (0,1,−3,1,0) in thirds, a different preparation. Supply flux +3 from 481 to 290. From 483 to 481 use +2 if active and +3 otherwise. To each other leaf use −1 if active and 0 otherwise. These fields give the required charge at every holder with zero other outward flux. Keep all exterior links fixed within each trial.

For all 27 colour words each active visit is the native exchange multiplied by an electric phase with price 5/108 when 481 is enrolled and 2/108 otherwise. The check uses the [registered gates](../../dynamics.py). Each layer agrees with its Level 1 counterpart up to a scalar. The scalar cancels separately in every colour probability, including conditioning with both outcomes retained, so the long colour comparison transfers by iteration. This argument leaves the absolute electric prices distinct.

* Each direct one-contact test against a fresh random tag gives 2/3 match versus 1/3 on a blank. In the first reply trial the A leaf launches at count 0, the B leaf reads at 2 and the A leaf first distinguishes the reply at 5. In reverse let A pass untouched, launch at 1, read at 3 and detect at 6. These are ensemble comparisons on the [two-reply protocol](both_replies.md).
* On all three pairs the reference and uniform preparations give relay repeats .694031 and .673077. The reply tag versus blank contrast on hits, less that contrast for a blank launch, is .029695 and .038862 per attempt. Earlier differences vanish. A .0001 error on each joint rate costs at most .0004 in that comparison.

## 2b · Test one shared flat geometry in objective reality

Use equal, stationary proper ticks on the flat reference, unit light speed, reciprocal travel and no faster shortcut. For each pair let one endpoint play centre and the other rim, with direct distance L. Both replies use the **same** roles and fixed stations. Let the distances of the two leaves to 483 be r and s. The signal may detour through 483. Require both physical returns in (4,5] and mean time **in excess of 2L** at most two ticks. This budget includes detours, all waiting and processing, excluding final rounding. It is a calibration, stronger than a bound on electronics alone.

Under [store and forward](both_replies.md#2b--bound-a-delay-without-synchronizing-clock-origins), 483 starts its last transmission at least three of its own ticks after registering the incoming signal. Thus the two physical returns take at least 3+2r and 3+2s. Their mean and the triangle inequality give

    1 < L ≤ v = r+s ≤ 2L−1.

Take a common flat Euclidean placement in any dimension. Write xᵢ for the leaf vectors from 483, rᵢ for their lengths, and Lᵢ,vᵢ for the chord and two-leg sum opposite leaf i. Put S=Σvᵢ. Then

    Σrᵢ² = Σvᵢ² − S²/4,
    3Σrᵢ² − |Σxᵢ|² = ΣLᵢ² ≥ Σ(vᵢ+1)²/4.

Hence f=11Σvᵢ²−3S²−2S−3 ≥ 0. Suppose all Lᵢ ≤ (3+√3)/4. Then 1 ≤ vᵢ ≤ B=(1+√3)/2. The quadratic f is strictly convex separately in each coordinate. At the corners of this box, with zero through three entries equal to B, twice f takes the exact values −6, 8−6√3, 10−6√3 and 0. Only the last corner can work. Equality requires a centred equilateral triangle with radii B/2. Thus

    max Lᵢ ≥ (3+√3)/4 > 1.183.

To compare with zero offset require [all pressure and clock hypotheses](dominant_rim.md#2b--consequences-in-a-shared-static-geometry) separately on each mounting. These include the paired long timing bins and drift bound, a common action and area calibration, the full proper energy including support, matched volume, static spherical Einstein relations, the central lapse minimum, dominant energy and nonnegative rim pressure. Then each Lᵢ < 1.022, a contradiction. The long appointment horizon, ruler, radial roles, cost identification and delay budget remain physical premises. A clock count does not establish them.

Even allow each measured chord and each leg in a mounting to differ by .035 tick from one common Euclidean placement. Its chords must exceed a=.965 and its two-leg sums must lie between a and b=1.044+2·.035=1.114. On that box Σvᵢ²−S²/4 increases in every coordinate since each derivative is at least 3a/2−b>0. Thus Σrᵢ² ≤ 3b²/4 < a², incompatible with ΣLᵢ² ≤ 3Σrᵢ².

## Timing controls and scope

Put leaf records at integer times and 483's at integers plus φ. For equal legs r the direct trials fit if both r±φ lie in (0,1]. The physical reply arrives at 4+φ+r. The equilateral limiting case takes r=B/2 and φ=r−1 with exact boundary arrivals counted in the ending bin. A larger equilateral example L=1.35, r=L/√3, φ=−.1 gives both replies in the fifth bin with excess below two. These check flat timings only.

In a branching path metric take r=.5005, L=1.001 and φ=−.499. All three pairs fit with excess 1.9995. Three separately remounted collinear pairs also fit. The [raw release](../../SPEC.md) assigns neither Euclidean separation nor axial alignment. The result tests a shared geometric reconstruction with additional calibrations. It gives no independent gravitational strength or absolute area.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.star_placement"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_star_placement"
~~~
