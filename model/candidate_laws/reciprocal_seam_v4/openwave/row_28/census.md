# Can the Level 202 clock distinguish two horizons?

**The same area hypothesis gives the same conditional Λ under v4.** The verified prefix of observer 0 has 13,952 productive ticks. Even granting the declared Planck tick as local proper time, the two-signal comparison below could lose less than 4.69 × 10⁻¹¹² of one tick in this budget. An integer clock can report zero loss for two different horizons. Neither proper area nor the lapse of a stationary shell was measured in these journals.

[Receipt](census.json) · [Rational bounds](census.py) · [Independent tests](test_census.py) · [Separate test of dependency order](expansion.md)

## What carries over

The [registration](../slice202/receipts/level202-r13952/registration.json) retains the common primary. The [manifest](../slice202/receipts/level202-r13952/manifest.json) SHA-256 is `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`, release `20261203-electric-seams-v1`, seed 2026120202. The check authenticates the registration, geometry and [central summary](../slice202/receipts/level202-r13952/level202-central.json). Observer 0 at offset 1597151118 begins its own count at its initial record. It has 284,099,809 origins before reaching the halo, with no closure seal. The observer's prefix length, number of reports and slice area measure no horizon capacity.

Take the [specified level and area](../../../../../paper/tex_fragments/DISCRETE_SPHERICAL_CAPACITY.tex#L1-L39). The full design has C = 20 × 4²⁰² cells. With P★ = 1.6309682414 and ℓ = 1.616255 × 10⁻³⁵ m, set A = C P★ ℓ². Distance and differential-age data helped select the level. Those data cannot serve again as an independent test. The [static implication](../../../reciprocal_seam/openwave/row_28/static_cap/Static.lean) needs the same late observer's four-dimensional de Sitter branch, where horizon area B obeys BΛ = 12π. Thus

    B = A   ⇔   Λ = 12π/A ≈ 1.0708228 × 10⁻⁵² m⁻².

This requires identifying the calibrated proper area with that horizon. The [finite theorem](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean#L17-L54) gives the curvature and squared rate. The area gives R = √(A/(4π)) ≈ 1.6737933 × 10²⁶ m. In the expanding vacuum description, freely falling comoving clocks infer c/R ≈ 1.7910961 × 10⁻¹⁸ s⁻¹ and relative acceleration per unit separation c²/R² ≈ 3.2080251 × 10⁻³⁶ s⁻². The vacuum rate is distinct from a total present expansion rate with matter. The displayed parameters are nominal. The Planck-length uncertainty alone gives about 2.2 × 10⁻⁵ relative standard uncertainty in Λ. The comparison imports no matter fraction or release phase.

## A test on one shell

A late central observer C₀ sends two pulses. An observer J supported on a stationary round shell records the interval between receptions and immediately reports it back. Both wait for the same two identifiable signals. Require a surveyed areal radius rℓ, proper shell area S = 4πr²ℓ², prompt radial paths with stationary propagation, and calibrated proper clocks. These are proposed roles and conditions. No tested slice receiver has been established as J or as the centre of this late static patch.

Under [the static response law](../../../reciprocal_seam/openwave/row_28/static_cap/README.md#one-comparison-that-could-discharge-the-missing-identity) the ratio q of shell to central proper durations satisfies q² = 1 − S/B. Thus an independent positive area and lapse give B = S/(1−q²). The target is q² = 1 − S/A. The [alternative allowed by the same census](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean#L118-L135) places A inside B = 4A. Keep **the same level, A and surveyed S**. It predicts q² = 1 − S/(4A). A lapse interval including unity has no finite upper area inversion at its upper endpoint. A zero measured loss by itself establishes neither saturation nor equality of areas.

For a rate calibration independent of absolute seconds, suppose two movable hands have stable but unknown gains a,b per unit proper duration. Use the first centrally and second on the shell, then exchange them and repeat in the same stationary conditions. Compare elapsed readings only after transport. The two shell-to-centre ratios are qb/a and qa/b. Their product is q². A single ratio with free relative gain fits either horizon. If the hands change their intrinsic gains between stations even the product need not measure q². The [registered counts](../../SPEC.md#which-clock-and-which-order) and [parent clock calibration](../../../reciprocal_seam/CLOCKS.md) leave this proper-time correspondence open.

## How much could a sharp counter resolve?

For the integer test, separately assume that each station has one tick per ℓ/c of its own proper time, with the same intrinsic gain and no need for a common epoch. This is stronger than the c6 convention alone. The gain must survive transport, support and any change of environment. An unknown relative gain g would replace q by gq and could mask either prediction. This single-interval result does not use the two exchanged hands above. Count **only** the difference of J's integer stamps, with an unknown fractional tick at the first reception. The centre emits at a separation of m whole ticks. Use the return solely to impose an integer budget N on the centre's elapsed ticks from first emission to final reply. A reply arriving between ticks k and k+1 needs a budget of at least k+1. The flight itself takes a real, generally nonintegral duration. Give the apparatus zero processing delay. This is a conditional resolution test, separate from the archive.

Write K = ℓ²/R² = 4π/(C P★) for the target. Then q = √(1−Kr²). Radial light in the static metric takes round-trip time

    T = 2 ∫₀ʳ dy/(1−Ky²) = 2 atanh(√K r)/√K,    m+T ≤ N.

The true clock loss is d = m(1−q). An integer stamp difference has loss either floor(d) or ceil(d), including every possible initial phase. Since q = sech(√K T/2) and sech(x)tanh(x) ≤ x for x ≥ 0,

    d ≤ K (N−T) T²/8 ≤ K N³/54.

At N = 13,952 the upper bound is below 4.69 × 10⁻¹¹². At m = 5,000 and r = 3,728 both areas permit the same reported loss, zero or one. These are example settings. No recorded route has been converted to an areal radius.

**A falsifier with margin.** Supply m = 10⁴¹ and r = 10⁴¹. The target loses 4 or 5 integer ticks. The larger horizon loses 1 or 2. A loss of 1 or 2 would contradict the target on this calibration. These disjoint ranges survive independent ±1% errors in r and K with N = 3.03 × 10⁴¹. They presume ideal clock rates, pulse identification and support. A relative drift of order 10⁻⁴¹ between the clocks already matters. No such accuracy is claimed.

## Minimum budget on this ideal instrument

This result concerns **one** shell interval, arbitrary unknown initial counter phase, fixed nominal calibration, and guaranteed separation from B = 4A. It uses neither the arrival time as a second reading nor phase-sensitive detection. The exact minimum integer budget for that problem is **3n + 2** centre ticks, n = 75419090684644002459758816326081402258522. This integer precision describes the mathematical design only.

At r > 0 the alternative loss is positive and smaller than d. When d < 2 both hypotheses allow loss one. Hence d ≥ 2 is necessary and m > 2. Put b = (4/K)^(1/3). To bound T from below let y = √(2(1−q)). The derivative of acosh(1/q) with respect to y is

    1/[(1−y²/2)√(1−y²/4)] ≥ 1 + 5y²/8.

Since y ≥ 2/√m and T = 2 acosh(1/q)/√K, integration gives

    N ≥ m + 2b √(b/m) + (5/3)(b/m)^(3/2).

The first two terms sum to at least 3b. For m ≤ 1.1b the last term exceeds 1.4. For m > 1.1b the increasing first sum exceeds 3.005b. The replay encloses π with alternating arctangent series and checks n−.083 < b < n. Both cases require N > 3n + 1, hence N ≥ 3n + 2 for an integer budget. This step does not assert that the real elapsed duration reaches 3n + 2.

Take m = n and r = n−2/5. Exact comparisons with the integer thresholds Kr² = j(2m−j)/m² give losses 2 or 3, against 0 or 1 after replacing K by K/4. The series bound T ≤ 2r[1 + Kr²/(3(1−Kr²))] places both replies within 3n + 2. This attains the bound and would require extraordinary precision in the radius and calibration. The separate test with margin avoids that fine setting.

## Replay

From the repository root the first command uses only the standard library. The tests compare the [common area calculation](../../../../cosmology.py), direct logarithmic travel times and the integer thresholds. No large journal scan is needed.

```sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_28
.venv/bin/python -B -W error -m "$p.census"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_census"
```
