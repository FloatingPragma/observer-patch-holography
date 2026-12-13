# Can two neighbours remove a clock ambiguity?

**Yes, on the unequal-price preparation.** Four terminal probabilities from a single prepared triple constrain the exchange angle per local count to **0.78527–0.78552 radians** with an absolute error budget of 0.0001 per probability and an explicit search bound of 1,200 radians. This holds separately for all six sharp histories at the second setting. The same test on the first setting admits a longer rotation even with exact readings.

[Observer readings](origin.md) · [Interval calculation](branches.py) · [Results](branches.json) · [Three-count control](test_branches.py) · [Earlier staged test](../slice202/turns.md)

## What the observers need

Use the A–H and A–B releases in the [record](origin.json) on the same registered v4 law, with the same recorded release count, fixed exterior, fresh independent terminal copies and no intermediate measurement. Use the two consecutive informative visits in their actual order. Most start at count one. If B is visited before the lower can leave H, start at count two. This is a prediction for follow-ups to the archived preparations. The receiver's initial-load journal contains no later charge or exchange-sign measurements.

At visit i, read the probability pᵢ of a negative charge on its leaf and the odd comparison probability oᵢ for the full exchange at that link. Let bᵢ be that leaf's initial sharp negative indicator. Both contacts have a common positive exchange angle g and each has a constant signed price difference Dᵢ, the price on the leaf minus that at A. From the [active-pair conservation equation](origin.md#two-reports-per-link),

    qᵢ = (1/2 − oᵢ)/(pᵢ − bᵢ) = Dᵢ/(2g),     kᵢ = √(1 + qᵢ²).

At the first informative visit the lower is certainly on the visited pair. At the second the lower is on that pair unless it is still on the first leaf. The untouched leaf of the second pair starts without the lower. Even after an initial neutral visit, the first leaf at the informative stop is H and its negative outcome still gives that excluded probability. Thus the available fractions are a₁ = 1 and a₂ = 1 − p₁. The two-word transition yields

    sin²(g kᵢ) = kᵢ² |pᵢ − bᵢ| / aᵢ.

The decoder receives the initial charge locations, ordering and four probabilities. It needs neither field label nor electric coefficient. The common exchange angle across visits is a hypothesis.

## Why a longer visit matters

For panel 00 the registered g is π/4 and the two prices have equal magnitude 1/12. Write w = √(g² + 1/24²). Multiply the duration of both visits by (π − w)/w ≈ 2.994383, leaving their relative prices unchanged. This preserves both q values and sends w to π − w. All four early probabilities agree exactly. A third count tests the interference that those readings missed.

| Sharp release and comparison | Registered | Longer exposure |
|---|---:|---:|
| 00, B negative at count 1 | .49969808 | .49969808 |
| 00, A–B odd at count 1 | .47349019 | .47349019 |
| 00, H negative at count 2 | .24999991 | .24999991 |
| 00, A–H odd at count 2 | .51326291 | .51326291 |
| 00, A–B odd at count 3 | .46237617 | .58510701 |
| 01, B negative at count 1 | .49996645 | .50388635 |

The [direct six-word evolution](test_branches.py) uses the v4 generators with the two exposures. The third comparison rejects this particular rival. The calibrated unit change from f = 0 to −1 also distinguishes it with the very first charge reading. The longer exposure is a control.

## Finite precision

Enclose each recorded probability with its error, then interval-evaluate k and the principal angle α = asin(k √(|p−b|/a)). Enumerate the ordered branches (jπ + α)/k and ((j+1)π − α)/k for integers j ≥ 0 up to the stated bound. Intersect the two lists. Reusing p₁ independently in the intervals can only enlarge the admitted set. At f = 0 there are 765 overlapping interval pairs for each of the six histories. At f = −1 the sole overlap for each history is the first branch on both contacts. The first interval is contained in the displayed range. The registered gain is in both intervals.

The budget is a sensitivity test on computed probabilities. There is no claim that a finite number of experimental copies has achieved that accuracy. The bound on g is supplied. [Simultaneous recurrence](../slice202/turns.md#with-exact-probabilities) gives arbitrarily long approximate alternatives at finite precision when the exposure is unbounded.

## Exact identification with two different prices

For the second setting the squared k values are 1 + cᵢ/π², with distinct cᵢ equal to 1/36 and 1/324 in some order. Here g = π/4. If another positive G gives the same exact four probabilities, each link requires

    G = sᵢ g + nᵢ π/kᵢ,     sᵢ = ±1,    nᵢ an integer.

If the signs agree, both integers vanish since k₁/k₂ is irrational. A rational ratio would make π² rational. Positivity then gives G = g. If signs differ, n₁/k₁ − n₂/k₂ = ±1/2. Put x = π² and Uᵢ = nᵢ² x/(x+cᵢ). Squaring twice requires

    (U₁ + U₂ − 1/4)² − 4 U₁ U₂ = 0.

Clearing denominators yields a rational polynomial in x. It is nonzero because the left side tends to ((n₁+n₂)²−1/4)((n₁−n₂)²−1/4) as x grows. Neither factor vanishes for integers. This contradicts the [transcendence of π](https://leanprover-community.github.io/mathlib4_docs/Mathlib/NumberTheory/Transcendental/Lindemann/Basic.html#Real.transcendental_pi), which implies that of π². This exact argument is an informal derivation on the stated two-word model.

This removes the need to stipulate the short branch for these particular exact comparisons. It fixes a dimensionless exchange angle on aligned local records. Conversion to seconds, an energy origin and the probe scale in [OW-23](../row_23/README.md) remain separate questions.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m "$m.branches"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_branches"
~~~
