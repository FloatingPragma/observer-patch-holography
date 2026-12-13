# Can a different clock calibration make the two action differences agree?

**No single velocity-dependent duration can explain both measured phase differences by rest prices alone on this guide.** This holds even if the three groups have unrelated rest prices, the clock correction has no specified formula and each comparison has its own constant time and position offsets. This test concerns the interpretation of phases as rest energy. It does not challenge the use of local observer clocks.

[Earlier launch and terminal probabilities](action.json) · [Decoder](duration.py) · [Intervals](duration.json) · [Checks](test_duration.py) · [Mass question](../row_15/README.md)

## The records

Use exactly the [two-speed experiment](action.md), Level 202 radius 13,952 of `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The archive supplies the guide. These phase settings, preparations and terminal records are simulated follow-ups. This is a new analysis of the same records, with no additional launches.

At home, holders 1374903965, 1374903280 and 1374902858 check for three neutral replies. The other team two sites along is 1374903963, 1374903259 and 1374902857. At speed .4 the teams compare after 35 continuing local counts. At .5 they compare after 28. Seven matched counts form a sweep. Each trial uses a fresh copy. The three-upper amplitude interferes with a single plus pair or with three singles. All settings have the same total stock count.

For each split and speed multiply the reply probabilities by the supplied launch weights to get R. With four settings recover the angle of

    R(1) − R(−1) + i [R(−i) − R(i)].

Call the angles at launch at home, launch two sites away, and terminal two sites away h, k, t. Check the two opposite sums agree. Keep the branch selected by the [finite mode calculation](action_test.py), with both phase differences smaller than one radian here. On uncalibrated windings this test needs more information. Read

    P = (k−h)/2,       L = (t−h)/(number of sweeps).

P is the spatial phase gradient and L the action difference per sweep at the moving receiver. The decoder uses only the settings, positions, counts and binary probabilities. The exact finite mode calculation and reverse propagation through the native priority order are independent checks of the identification P = dL/dv on this family.

## A comparison that removes the unknown prices

Suppose there is one differentiable duration per sweep f(v) such that the action difference in either comparison i is

    Lᵢ(v) = aᵢ + bᵢ v + cᵢ f(v),       Pᵢ(v) = bᵢ + cᵢ f′(v).

The two constants aᵢ,bᵢ allow arbitrary linear endpoint phases. The coefficients cᵢ need not be additive in the number of uppers. This allows nonlinear velocity calibration inside f. It assumes the same ruler and correspondence between velocities for both splits and an action that depends on the preparation only through these constants.

Take v₀ = .4, v₁ = .5. Subtract each starting tangent. The following quotient must be identical for both splits, because all three constants cancel.

    [Lᵢ(v₁) − Lᵢ(v₀) − .1 Pᵢ(v₀)] / [Pᵢ(v₁) − Pᵢ(v₀)].

| Triple compared with | Change of P | Quotient | Enclosure with errors |
|---|---:|---:|---:|
| Single and pair | .04932584 | .04265417 | [.0424360, .0428725] |
| Three singles | .06025365 | .04305803 | [.0429505, .0431656] |

The denominator is separated from zero in each case. With absolute errors of 5 × 10⁻¹¹ per raw probability and 10⁻⁸ per launch weight, interval propagation leaves a gap above .000078. With 8 × 10⁻¹¹ probability error the same enclosures overlap. This is a required precision, with the launch model and aligned addresses fixed. No hardware resolution is inferred. A synthetic common duration with unequal prices and offsets passes. An inconsistent fourth phase fails the quadrature test.

The [source action](action.md#the-gap-for-every-common-speed) already shows a term proportional to (n³+3n)v⁴ after the additive quadratic part. These two finite records show why an arbitrary common change of time scale cannot absorb all the relative response. A velocity-dependent internal contribution, changing launch shape or a different channel can matter. The prepared neutral waves spread near rest. This does not establish anything about the true rest prices of stable baryons, and it does not force a new repair rule.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.transfer
.venv/bin/python -B -W error -m "$m.duration"
.venv/bin/python -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_duration" "$m.action_test"
~~~
