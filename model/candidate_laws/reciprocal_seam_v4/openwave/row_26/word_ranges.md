# Can independent field echoes measure the fivefold area response?

**The ten surrounding stations cannot interpret all their first replies as direct optical ranges in a nearly flat three-dimensional ball.** This holds even if their clocks run at different rates. Four stations alone admit a reconstruction at constant volume with the predicted 5:1 area-loss ratio, and another with ratio 1:1, in exactly the same timing bins.

[Readings](word_ranges.json) · [Path calculation](word_ranges.py) · [Full field replay](test_word_ranges.py) · [Area prediction](word_angles.md#what-would-a-spatial-instrument-have-to-read)

## 2a · What can the stations actually survey?

Use Level 4, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Use the [correlated reference](contact_clock.md) and the two changes, toward the uniform choice of an odd pair or the particular antisymmetric 01 pair on 291–290. All five holders 291–290–481–483–480 have charge +1 in thirds throughout, with the [same balanced exterior](shared_relays.md).

**All six seams incident to these five holders have face 105 on both sides.** No transverse electric increment reaches any of those seams. A measurement of the common face alone cannot separate the five positions. Move the survey outside, using observer 482 on a live edge of that face. Address the other stations by their own incident faces.

| Observer | 482 | 278 | 276 | 285 | 300 | 309 | 400 | 489 | 486 | 530 | 705 | Control 279 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Face | 105 | 103 | 104 | 109 | 113 | 115 | 154 | 159 | 182 | 190 | 260 | 106 |

These are prepared follow-ups using the [inherited free field](../../../reciprocal_seam/SPEC.md#declared-construction) with fixed matter, on copies separate from the colour measurements. The assigned field at launch is a gradient, so its circulation vanishes. The transverse pulse leaves every charge and every guide electric value unchanged. All three colour preparations therefore give the same field trial. The registered release alone has a fixed exterior. Even a product continuation of the two experiments would keep the same field result by the [bridge calculation](../rest_reference/field_blind.md). The joint evolution is an extra hypothesis.

Use the [signed pulse and mirror](../row_27/triangle_echo.md). The sender adds ±.1 to its face potential q. Each continuing count updates raw flux p by −CᵀCq/3 then q by p/(3A), with signed incidence C and chart weight A. At the end of each count an enabled mirror adds its local p to its q. The sender measures p on its original face. Take the positive minus negative mean, mirror enabled minus disabled, divided by .2. Each stop uses fresh copies. Keep all attempts. This supplied aperture and mirror protocol has no colour inputs. Face 105 has weight 13 and **40** nonzero boundary entries. Access to that face represents an extended instrument.

* In both directions every comparison with 482 returns first at **two** counts. Every comparison between the ten others returns first at **four**.
* The stations were selected from the wiring. For adjacent faces sharing m active edges the first outgoing coefficient is m/3. For nonadjacent faces in this table it is Σ m₁m₂/(27A) over shared neighbours. Face 105 always contributes to the latter. The first reply is the square of the outgoing coefficient by reciprocity. The [test](test_word_ranges.py) checks the predictions on all 110 ordered pairs by running the field step with each mirror enabled and disabled.
* The least predicted signal is at least 1/351². At absolute error 10⁻⁸ per raw mean, a .000004 threshold separates these onsets, allowing 2 × 10⁻⁷ error in the contrast. The heights serve only to resolve the time bin.
* Substituting 279 for 276 leaves the central return identical at two counts and 4/9. The held comparison with 278 changes from four counts to two, at 1/9. Central returns alone miss this difference.

## 2b · A range inequality requiring no clock synchronization

Test one reciprocal static optical geometry. Assume direct return over the same shortest path and that only final reception is rounded up. For each outer sender i let τᵢ be its own fixed count duration in optical units and bᵢ ≥ 0 its total extra delay on the central trial. Let rᵢ be the central distance and dᵢⱼ the distance to another station. Permit the extra delay on that second trial to exceed bᵢ by up to .19τᵢ. The observed bins require

    2rᵢ + bᵢ ≤ 2τᵢ,     2dᵢⱼ + bᵢ + .19τᵢ > 3τᵢ.
    dᵢⱼ > 1.405 max(rᵢ,rⱼ).

The last inequality uses both directions. It depends on each clock staying steady within the survey, with no constraint between stations' rates.

There must be two central directions with dot product at least 1/6. For ten unit vectors in three dimensions their Gram matrix G has Σ Gᵢⱼ² ≥ 100/3 by rank, and Σ Gᵢⱼ ≥ 0. Thus Σ (1+Gᵢⱼ)(Gᵢⱼ−1/6) ≥ 100/6. The diagonal already contributes exactly this much. If all other entries were below 1/6 at least one summand would be negative and none positive. A coincident central station fails the distance test directly.

In flat space this pair is at most √(5/3) times its larger radius apart. The test even allows an optical polar metric no larger as a quadratic form than

    dr² + R² sinh²(r/R) dΩ²,      R = max rᵢ,

on the whole surveyed ball. This is an explicit comparison assumption, including space forms with curvature at least −1/R² on a regular polar patch. The comparison geodesic stays inside the ball. At larger pair radius zR, 0 < z ≤ 1, the smaller radial coordinate maximizes comparison distance at zero or zR by convexity of the hyperbolic cosine law. Thus distance in units of R is at most

    max(z, 2 asinh[√(5/12) sinh z]) < 1.401 z.

The second function is convex and vanishes at zero, so test only z = 1. The [rational check](test_word_ranges.py) bounds cosh(1.401) above the required 1 + (5/6)sinh²(1). This contradicts the observed timing constraint. Extended apertures, storage at intermediate contacts, larger differential delays or a different optical geometry can evade the test.

## What a smaller triangulation leaves undecided

Keep 482 and the first four outer stations only. Even granting equal unit ticks, prompt Euclidean travel and a tetrahedral proxy for the region, place the four at the even sign flips of .56(k, 1/k, 1) about 482. For 1 ≤ k ≤ 21/20 all radii lie in (.5,1] and all six edges in (1.5,2]. The squared extremes follow from the endpoint checks since the varying sums of squares are monotone on this interval. Volume is 8(.56)³/3 throughout. Surface area is

    A(k) = 8(.56)² √(1 + k² + k⁻²).

Try k = 21/20 − t/100 toward the random odd pair and k = 21/20 − t/20 toward the held pair. The positive loss slopes at t=0 are .00269221 and .01346104, exactly in the required ratio. Using the first k in both trials gives equal losses. Nothing in the bins selects these continuations. With regular reference k=1 the first derivative would even vanish.

These are controls for timing resolution. They do not identify a tetrahedron with the proper ball of the [regional theorem](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293). The complete timing survey rejects this particular direct ruler. It leaves the physical area, volume and coupling open.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.word_ranges"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_word_ranges"
~~~
