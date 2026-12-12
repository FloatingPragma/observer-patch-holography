# Can the same two owners change the apparent lapse?

**Yes, if they use raw interference visibility as radius.** Changing only the number of tours takes the proposed lapse from 0.69325 to 0.96292. Both [field clocks](../README.md) still recover 1/3.

## Same opening, two terminal tests

At [faces 38077–38078](https://ldc.floatingpragma.ai/catalogue.html#pairs/live/38077-38078/0), A and B are owners 1360103518 and 1360103513. The [archive](../../../../row_26/catalogue_source/broadcast/STOCK.md) supplies the sharp opening. One extra 82-byte sample in [the replay](read.py) verifies B’s quiet slot 2 to owner 1360104230 at slot 0. That owner records a single of charge +1 in thirds. Replaying the seeded draw identifies colour 3. The [receipt](record.json) pins the manifest and sample digests for shot 0.

The rest is a simulated follow-up. On independent copies after zero or one free record, park the field. Exchange B’s lower label with the helper’s colour. This writes +4 on B’s outgoing seam, orthogonal to the mode. Now A and B hold charges 0 and +1 in both tests. Keep the same matched fields, zero initial projected background and coherent displaced c5 blank as in the [original circuit](../../../../row_26/catalogue_source/README.md). Those preparations require separate justification in an acquisition.

Run the 28 full exchanges once or twice. Each tour returns every label, avoids the helper and writes −Cu, reversed for the inverse. At the opening use separate copies to compare quadratic work against the reloaded reference. For m tours, κ = 18, X₀ = −3 and λB = ‖Cu‖² = 14,

    W± = (14m² ∓ 2mX₀)/(2κ).

Use the coherent split and inverse comparison with the m-tour circuit. A counts arrivals of the colour over all trials. The two arrival paths differ by 2mCu up to sign. With no path record, Ω = √(7·29/36) and Y₀,Y₁ = 0,1,

    Wₘ = W₊ + W₋,   Vₘ = exp(−Wₘ/Ω),
    Pₙ = (1 − Vₘ cos(2mYₙ/κ))/2.

| Tours | W₊, W₋ | Vₘ | P₀ | P₁ |
|---|---|---:|---:|---:|
| 1 | 5/9, 2/9 | 0.720697 | 0.139651 | 0.141873 |
| 2 | 17/9, 11/9 | 0.269781 | 0.365109 | 0.368426 |

## What survives an unknown common loss?

For stable observed contrasts vₘ = ηVₘ with common η > 0, the opening and the electric turn cos θ = 11/18 identify

    δ = sin θ · log(v₁/v₂)/(W₂−W₁),   η = (v₁⁴/v₂)^(1/3).

The [tests](test_strength.py) recover δ at η = 0.8, show the bias with unequal losses and reject total path erasure. Independent amplitude integration keeps both outcomes.

At 2³⁸ independent trials per setting, Hoeffding and a union bound give at least 99% simultaneous coverage for four proportions within 0.000003488 of these ideal means. The receipt forecasts estimator ranges with exact work and turn. No counts were drawn. Both single-setting clock ratios lie between 0.997 and 1.003 while the ratio from √(1−V²) stays below 0.721. This excludes a stationary radius equal to raw V for those matched events. δ calibrates a free field step. A correspondence to proper duration and the physical horizon remains open.

From the research repository root, add `--full` to the reader for the mounted sample check.

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.catalogue.strength
d=$(printf %s "$p" | tr . /)
python3 -B -m "$p.read" | diff - "$d/record.json"
python3 -B -m pytest -q -W error -p no:cacheprovider "$d"
~~~
