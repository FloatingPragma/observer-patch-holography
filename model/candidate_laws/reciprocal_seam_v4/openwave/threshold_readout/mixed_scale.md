# Can two disjoint probes identify an intrinsic change in strength?

**Holder 14 can read a joint response even though the two probe circuits share no edge.** The first charged frequency and one detuned visit predict .07900747 radians per sweep for the middle wave, on both lengths. Reassigning the same incident wave to two different circuits gives .22293753 on the shorter guide. The interaction depends on which parts of the wave the observers reverse together.

[Terminal probabilities](mixed_scale.json) · [Calculation](mixed_scale.py) · [Independent rotations and balance checks](test_mixed_scale.py) · [OW-23](../row_23/README.md)

## Preparation and rulers

These are calculated follow-ups on Level 1 wiring from release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Choose a guide admitting disjoint returns. Release its first six or all twelve holders under the [registered priorities](../../SPEC.md#the-local-comparison). Each sweep takes three aligned local counts including waits. Use fresh copies at each stop.

    14 → 32 → 35 → 34 → 73 → 53 → 55 → 54 → 57 → 77 → 79 → 76

Put a negative lower at 14 and eleven identical colours on the other sites. Put charges −3 each at 0, 1 and 2 and +1 at 3 in thirds. For lower position i from zero, set the forward electric writing on cut j from one to +2 if i ≥ j and −2 otherwise, plus the probe uⱼ. Unused path links stay at −2. Keep the signed exterior in the receipt fixed except for the probe returns. Outward sums agree for every location.

Choose x,y independently from ±1 and apply u = xa + yb. Each probe consists of unit loops, closing each marked cut by its recorded exterior path. The two groups share no edge even on the outside. At every fixed position the direct electric square has zero mixed term. In the table a takes the listed cuts of the incident wave and b takes the rest.

| Incident wave | a+b on six holders | Cuts in a | Joint phase J | J/(‖a‖ ‖b‖) on six | On twelve |
|---|---|---|---:|---:|---:|
| π/3 | 1,1,0,−1,−1 | 1,2 | .32026991 | .16013496 | .08006748 |
| π/2 | 1,0,−1,0,1 | 1 | .07900747 | .05586672 | .02793336 |
| 2π/3 | 1,−1,0,1,−1 | 1,2 | .04017396 | .02008698 | .01004349 |
| π/2 regrouped | 1,0,−1,0,1 | 1,5 | .22293753 | .15764064 | — |

On twelve holders append a zero then the reversed negative of each probe. The [neutral ruler](extent.md#results-with-a-separate-ruler) uses a separate upper among vacancies and measures h = 1−cos k by summing the odd probabilities of adjacent exchanges. The normalized incident wave is √(2/N) sin(jk). Only the equal-sign settings are guaranteed to be this wave up to sign. Opposite signs generally mix wavelengths. Regrouping preserves the incident wave and exchanges the two individual guide norms. J is a finite difference at integer settings.

## Forecast from two charged readings

Without probes the first gap r measured by endpoint returns is .25268026 on six holders and .06703750 on twelve, in radians per sweep. Invert the [uniform guide dispersion](extent.md#where-the-first-line-comes-from) on the branch near π/4 using the first neutral reading h₁,

    cot g = [cos(r/2) − 1 + h₁] / sin(r/2).

To reach the electric price that the [balanced flight](local_onset.md) misses, launch the lower at 35 with corresponding electric writes. Apply one loop adding +1 to cut three. Its first visit to 34 changes that writing from −1 to +3 on transfer. Separate terminal copies give transfer probability p = .49976143 and exchange-odd probability o = .47643274. Conservation of the joint generator during this visit gives 8χp = 2g(½−o). Thus both lengths read g = π/4 and χ = 1/108 under the common quadratic convention.

Relative to keeping the launch at 14 parked, the electric price at i is dᵢ = 8χ Σⱼ≤ᵢ uⱼ each count. Forecast the lowest angle of a sweep using alternating contacts then one idle layer, paying d each layer and g times each active adjacent difference outer product. The [tree ordering and reflection proof](collapse.md#which-effects-cancel-exactly) applies. Every contact mixes, so all lines are simple and visible at 14. Interpolating mathematically from zero probe shifts any angle by at most 3 max|dᵢ| ≤ 96χ = 8/9. The arc (−1,2π−1) contains the continuation from the free angles in [0,π). On doubling, d mirrors exactly. In reflection-even combinations the joining exchange vanishes and the lowest line is inherited. Thus J repeats while division by the two guide norms halves it. No mixed reading enters the forecast, including for the middle wave. This is an exploratory prediction without a blind preregistration.

## Reading the joint phase

At each setting split equally between release and parking with the same launch price still accruing. Holder 14 compares two port probabilities for relative phases 1 and −i. They give the complex return relative to parking, z(t) = 2P−1 + i(2Q−1). The [endpoint decoder](collapse.md#what-the-holders-compare) uses sweeps 0 through 36 to recover all N lines and predict sweep 43. Every held return agrees within 10⁻¹⁰. Call the lowest relative angle θₓᵧ.

A price common to release and parking disappears here. To recover its mixed part, coherently compare x = −1 and +1 for each y after one sweep. Pay every exterior price. Subtract the two-unit difference on the first group of loops in the plus arm to align the writes. For endpoint amplitudes l,r read separate returns L,R and joint probabilities P = |l+r|²/4 and Q = |l−ir|²/4 of the selected port and lower at 14. Then

    Cᵧ = 2P − (L+R)/2 + i [2Q − (L+R)/2] = conjugate(l) r,
    J = Σₓᵧ xy θₓᵧ − arg(C₊/C₋).

Holder 14 has one visit. A departure cannot return within that sweep. Its stay amplitude equals the parked phase factor times a local factor depending only on x, since cut one belongs to a. Hence the ratio recovers the mixed parked phase modulo a full turn. It is zero here. A planted common price .0025xy per count leaves every separate return unchanged and adds .03 to J on both middle trials. The [coherent apparatus](arms.md) requires calibrated phases, joint control of the first probe and no surviving arm record. A correlated analyser phase can imitate this extra price.

## Which part changes when we regroup?

Let S(v) = θ₀(v) + θ₀(−v) for the lowest angle relative to parking. With the measured common shift zero, J = S(a+b) − S(a−b). Both middle groupings give S(a+b) = −.01415422. The second term changes from −.09316170 to −.23709175. **All the difference comes from the settings where the observers reverse only part of the wave.**

A comparison of pure waves alone is possible with the same records. Write q = broad, w = fine. Then S(q) − S(w) = −.06025629 radians per sweep on either length at equal guide power. This is the mixed response relative to parking for the odd and even parts (q+w)/2 and (q−w)/2. Switching the even cuts independently of the odd ones changes q into w. Reversing one fixed loop as a whole cannot do that.

The two parts require a shared exterior. Indeed, disjoint guide supports imply |a+b| = |a−b| pointwise. For two distinct path sine modes of equal norm, the first cut then forces the wave numbers to be k and π−k. The signs alternate between the modes, putting cuts one and two in different groups. Both cuts are nonzero since k ≠ π/2. Each circulation would need a return at holder 32, whose sole remaining edge runs to 70. With the recorded closures, the exterior contributes −152/36 and −528/36 radians per sweep to the mixed parked phase on six and twelve holders respectively, on the source convention before wrapping. Subtracting the matching parked reference cancels these terms and any other price shared with parking. This control isolates the induced part and loses sensitivity to the planted common price.

**Price check.** Sum every relative line on the continuous branch above. By the [determinant identity](collapse.md#which-effects-cancel-exactly), the exchange trace cancels between opposite settings. Each cut j shifts the price at N−j locations on each of three counts. For v = a+b,

    χ = Σᵢ [θᵢ(v) − θᵢ(−v)] / [48 Σⱼ (N−j) vⱼ].

All seven panels give 1/108. The denominators are 288, 144 and 96 from broad to fine on six holders and twice those on twelve. The angle bounds below imply absolute price error below .000029 with exact settings. The inference assumes the common quadratic electric form and the specified phase lift. A wrapped determinant alone does not supply it. Trace-free changes can escape this check.

## Resolution and scope

Assume absolute error ε = 10⁻⁸ per probability, exact preparation, timing, dimension and apparatus. For the 36 by 36 return and shifted return matrices the norm error is at most η = 72√2 ε. Whiten both in the fixed nominal range with smallest positive Gram eigenvalue λ. Each error is then at most η/λ. The nominal shifted matrix is unitary. For nearby exact N-line data the compressed Gram remains invertible, so the generalized roots still give all lines. Inverting the perturbed Gram moves the matrix by at most 2η/(λ−η). The normal resolvent bound and disjoint root disks give angular error ≤ 2 asin[η/(λ−η)] by continuity. Spacings exceed .004, λ exceeds .009 and the unprobed λ exceeds .18. Angle errors are below .000227 and .000012 respectively. Each |C| exceeds .49 with complex error ≤ 3√2 ε, giving combined J error below .00091. Vary r/2 by .000012, h₁ by (N−1)ε and p,o by ε. Summing the four bounds 6|δg|+96|δχ| gives forecast error below .0054. This is a required precision on probabilities.

**OW-23 remains open.** The [earlier loop response](induced.md) extends to multiple lengths and incident scales. The charged gap varies with extent while the joint phase stays fixed. Regrouping changes that phase at fixed gap and incident scale. A fixed microscopic coefficient allows a varying effective coupling, but these comparisons alone cannot separate it from the prepared charge response. The [matching and threshold hypotheses](../../../../../Lean/Screen/RGRepresentationFrontier.lean) still need an independently identified lightest active charge and a prediction of the onset across probes after accounting for their geometry.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m "$m.mixed_scale"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_mixed_scale"
~~~
