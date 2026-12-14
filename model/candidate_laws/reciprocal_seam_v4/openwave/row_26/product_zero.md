# Does adding independent copies fix the area zero?

**Only with an extra rule about which records survive.** Two readings of the same colour trials both satisfy the entropy test. They predict different accelerations and disagree on whether the held ray can pass.

[Three readings that cancel the area zero](area_ratio.md) · [A second equilibrium](unique_reference.md) · [Independent checks](test_product_zero.py) · [Colour records](prompt_balance.md) · [Flat calibration](flat_strength.md)

## Add records, or multiply contrasts?

Use the same Level 1 reference and uniform preparations at 0, 16 and 12. The [pinned comparisons](flat_strength.json) give the first-arrival contrast C = (1+3p)/8 for either contact after averaging, with p the timed odd probability. The reference gives C★ ≈ .208954 and entropy slope s ≈ .550073 per unit p per pair. The uniform preparation gives .240385. The nonzero slope fixes K = 8s C★²/3 **within** the reciprocal rule.

* Retain the list of contrasts. Sum K/C + b/2 per contact. Every b≥0 gives zero for the empty list and adds on independent copies. The whole path has two terms. No fixed-volume derivative sees b. The blank is a uniform occupied colour. Three vacancies have no such colour trial. Neither supplies an absolute area zero. The [paper's stationarity test](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L5120-L5140) also leaves a constant and a term proportional to volume undetermined.
* Instead **require** one scalar per product of independent trials. For example the mean product of the separately normalized tag-minus-blank scores equals the product of the contrasts. Discard their factorization. Require f(CD)=f(C)+f(D), with empty product 1. This is an extra instrument prescription. Registered v4 supplies no such geometric rule.

In the second case a reciprocal f cannot work even with a free constant. Put x=1/C. Matching two copies forces that constant to K(x²−2x). Three copies then miss by Kx(x−1)². Conversely continuity just at C★ suffices to force f(C)=−λ log C. Choose integers m,n increasing with m/n tending to log C/log C★. Then D=C^(n/m) approaches C★, inside the interval realized by varying the mixture. From n f(C)=m f(D) take the limit. The reference slope fixes λ=8s C★/3=K/C★.

This rule also passes the [finite entropy check](prompt_balance.md#why-the-upper-bound-holds-on-all-26-channels). Its second derivative in p is at most 9λ, so the change per pair is at most −sΔp + 1.38(Δp)². The pair entropy gain is at most sΔp − 2(Δp)² and the whole gain at most twice that. Use the two pair contributions for the whole, taking the logarithm **after** pooling the ages.

## Where the predictions separate

Use each whole reading P = 2f(C) as η times proper area without further offset, at the same flat radius in tick units. Then G/τ² = πL²/P★ and the initial slope of x²τ times inward area-radius acceleration toward the uniform trial is π(de/dt)/P★ by the [flat-source calculation](flat_strength.md#two-held-observations).

| Rule | P★ in nats | Acceleration slope | Contrast at 1.10 times flat radius |
|---|---:|---:|---:|
| Reciprocal, b=0 | .613011 | .674729 | .172689 |
| Product | .959757 | .430960 | .150404 |

The product rule gives .639 times the reciprocal strength. A second independently surveyed flat radius tests C★/1.21 against C★^1.21. The gap exceeds .021 even allowing .0003 error in each contrast. Neither interpretation has a calibrated second region.

For the **full uniform change**, keep the [echo assumptions](echo_energy.md#how-sampling-changes-the-answer). The reciprocal calibration forbids direct passage from R to 2R at launch sine .8. The product calibration permits it on the 128-count trial. Here is a synthetic example with the same nominal proper energy, measured contrasts and timing bins. Put I=(P★/P)^(3/2), X=r/R and

    D=31(I−1)/3,   U=1+D X²⁸,   y=1/U(1),
    log N=(y⁻²−1)X⁴⁰⁹⁶/8192.

It has the required proper volume, increasing NU and vacuum-matched rim lapse slope. In the [energy integral](echo_energy.md#eliminate-the-unknown-radius) bound J−(1−y) between yD²/114 and D²/114 by integrating (U−1)²/(2U). Use the same static radius normalization and sampled relay as in that test. Both round trips in flight lie in (2.735,2.811) rim ticks. The flat nonflight delay is below two. The vacuum escape sine is (3√3/2)y(1−y²) ≈ .8599. A direct arrival at .8 would therefore separate these hypotheses in one direction. A miss would not select either one. The example establishes compatibility of the timing and scalar calibrations only.

The example at power 4096 has z ≈ 1.000678. If the two-tag calibration is extended to a million counts this example fails. Keeping the volume and mass profile, change the lapse exponent to m=2²⁵ and the denominator to 2m. The same rim derivative now gives (2²⁰+2)(z−1) < .087, preserving the required relay margins even that late. This is a different synthetic profile with a much thinner transition. Neither control weighs a v4 source. The [long test](../row_27/long_tags.md) itself used the 1% preparation.

~~~sh
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs model.candidate_laws.reciprocal_seam_v4.openwave.row_26.test_product_zero
~~~
