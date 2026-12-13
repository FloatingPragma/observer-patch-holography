# What survives if a contact can leave an unread mark?

**The private answer and a spatial contrast survive every visit that passes the [two colour tests](../onset/two_charts.md) exactly.** Motion needs another comparison. On the repeating three-holder path, two sharp launches read at the same fourth count suffice to establish coherent motion at every later count. No conservation of an energy or measured price is assumed.

[Native calculation and controls](test_two_colours.py) · [Terminal settings](SCOPE.md) · [Why the preparation was chosen](DESIGN.md)

## What the colour tests alone buy

Use the [registered path](../../SPEC.md#which-clock-and-which-order) on Level 1, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. In order x,y,z the holders are 0,16,12. They match continuing counts from release, including waits. A visits y,z then B visits x,y with fixed link readings −1,−2 in thirds. These are predictions on the archived wiring for fresh simulated launches. Prepare colour 1 except for one private answer in colours 2,3. Keep the exterior unchanged. At a chosen count each holder reports background or the answer in the announced basis. Count missing, multiple and wrong answers as failures. Use separate launches for the local sign comparisons.

On each active pair the nine product preparations in two calibrated bases test only whether the **unordered** pair of colours agrees with the input. The [one-visit theorem](../onset/two_charts.md#what-exact-agreement-forces) gives amplitude operators aI+bS, with S the pair interchange. Require this local operation on every actual visit, independent of the spectator, with no other change of the colours. It may vary between visits. All unread outcomes are included.

* In the single-marker description each operator acts as (aI+bP) on address and identity on the private two-dimensional answer, where P swaps the two addresses. Thus at **every** stop the answer is recovered with certainty in its matching basis, including sums and differences. An entangled reference would also be preserved. The same argument protects the [symmetric internal answers](polarized.md#why-all-the-position-tests-transfer) for several markers wherever the pair premises hold. It gives no guarantee that markers stay together.
* Every address operator commutes with the projector onto the uniform vector. Trace preservation therefore fixes that projector's mean at 1/3 on any sharp launch. For the address array R reconstructed by the [four local settings](SCOPE.md#four-local-settings-suffice-for-the-spatial-tests), the three odd probabilities (Rᵢᵢ+Rⱼⱼ−2 Re Rᵢⱼ)/2 sum to (3−1)/2 = 1. The end-to-end odd probability is at most twice the sum on the two contacts by the squared triangle inequality on each pure component. Thus **the two enrolled probabilities sum to at least 1/3**, even for mixed R.

Both results tolerate unread exchange parity. Parking, whole transfer and random permutations also pass. A uniform address wave has zero odd contrast and fails the sharp launch condition. No claim about motion follows yet. With apparatus memory, a test on its initial setting alone would leave later visits unchecked.

## Two launches, one terminal time

Now require fixed channels for A and B with fresh apparatus each time, no shared random setting or hidden memory, and the supplied repeating calendar. Prepare a sharp replacement at x or z. Without looking in flight, record its location at count **four**.

| Start | At x | At y | At z |
|---|---:|---:|---:|
| x | 2/16 | 10/16 | 4/16 |
| z | 13/16 | 1/16 | 2/16 |

For each contact D let ζ_D be the multiplier on its odd-even block. It is the overlap of the two unit apparatus vectors, so |ζ_D| ≤ 1. Put t_D = (1−Re ζ_D)/2, the probability of changing sides from a sharp input. Starting at x, reaching z takes one transfer at B and one at A, as the first A leaves x alone and the last B leaves z alone. Hence **t_A t_B = 1/4**.

For either endpoint let D be its incident contact and E the other. Its home probability is the return through D,E,D. Write t = t_D and u = t_E. Then

    r_D = (1−t)² + (1−u)[t² − (Im ζ_D)²/2].

Indeed each channel is a mixture of unitary turns with odd phase w on the unit circle and mean ζ, since their action agrees on every parity block. Write h=(1+w)/2 for stay and k=(1−w)/2 for transfer. The return amplitude for independent turns is h′_D h_D + k′_D h_E k_D. Averaging its square uses mean conjugate(h) k = −i Im ζ/2 and Re mean h_E = 1−u.

Add the outward probability q = tu to either return. Completing the square gives

    r_D + q = 3u/4 + (2−u)(t−1/2)² + (1−u)[1−(Im ζ_D)²]/2.

Both left sides equal 3/8. The terms on the right are nonnegative, so both transfers are at most 1/2. Their product 1/4 forces both to be 1/2. Each equality now forces |Im ζ| = 1. Neither apparatus retains any mark of exchange parity. Both contacts are unitary half turns with odd phases ±i.

The remaining z to x reading fixes their **relative** sign. Substituting the four turns into B A B A gives (11+2 Im ζ_A Im ζ_B)/16, hence 13/16 for equal signs and 9/16 for opposite signs. Conjugating both leaves every sharp location history unchanged. To choose the registered sign, on a fresh x launch at count two read local X at x and Y at y in the [stated convention](SCOPE.md#four-local-settings-suffice-for-the-spatial-tests). Their mean product −Im ζ_B is +1. Equivalently the two [original switching comparisons](../onset/choice.md#reading-the-original-switching-reports) alone give Im ζ_B/2 = −1/2 on x and (1−Im ζ_A)/2 = 1 at z on (y+i z)/√2, directly fixing both turns.

Either common sign predicts the [age comparison](SCOPE.md) zero at equal counts and 1/4 two counts apart for x at all waits. The two histories differ initially by one sweep with squared overlap 1/2, then undergo the same unitary sequence. The [three-count bound](../consensus/REVIEW04.md#a-check-independent-of-the-chosen-position-mixture) supplies interference of magnitude at least 1/√32 somewhere in every three successive stopping counts for any pure address launch.

## What could fool a shorter test?

Fair independent stays and swaps reproduce the 1/4 outward rate but give 3/8 at home. Conversely choosing both ζ = −1/2−i√(5/8) gives both 1/8 returns with an unread mark, but 9/16 outward. A controller could reproduce the first four visits then park. The extension to every wait depends on repeatability.

With the **exact** pair premise, suppose all three location probabilities used for the magnitudes have absolute errors ≤ .001 about the table. The same identity gives u ≤ 4(r_D+q)/3 ≤ H = 4(.377)/3. Therefore t = q/u ≥ 3q/[4(r_D+q)] ≥ .498 by taking q = .249 and r_D = .126. These bounds apply in both directions. The deficit 1−(Im ζ_D)² is at most 2[.377−3(.498)/4]/(1−H), giving |Im ζ_D| > .9929. This finite error estimate does not prove perpetual purity. [Errors in the pair tests](../onset/chart_margin.md) are a separate question.

These comparisons were selected with the rule known. Their predictions distinguish competing exposures on the supplied path. Independent physical selection of the chart, launch and repeated exposure remains outside this inference. No binding, new particle species or change of grade follows.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_04
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_two_colours"
~~~
