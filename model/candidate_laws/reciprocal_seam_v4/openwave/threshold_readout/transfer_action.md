# Measuring the charged part of the action with one reference

**Start with N alone.** An exchange question at the end creates two alternatives. A later comparison with the part that stayed in N resolves a charged transfer line without supplying its target as a second preparation. At counts 4 and 8 the same instrument predicts a signed reading of −.00456019 at count 12. Dropping the three colour signs in a direct action predicts +.221389 instead.

[Recorded probabilities](transfer_action.json) · [Source and receiver](transfer_action.py) · [Checks](test_transfer_action.py) · [Internal action](sign_action.md) · [Earlier transfer clock](sector_clock.md)

## One launch and nine terminal routes with two quadratures each

Use the [held ten](../row_15/nine_meter.md) from 1557806147 to 1557806862 on the Level 202 radius 7,904 path. Release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`, supplies the wiring. This is a simulated preparation under registered v4. Use the selected stationary N line x just before A, fixed zero exterior and parked faces. Hold exchange 8, keep all electric prices including that link, and count four continuing records per sweep, including waits. The receipt distinguishes the native and held layers.

1. Holders 1557806850 and 1557806862 measure the [full exchange](../../SPEC.md#the-local-comparison) S at positions 8 and 9. Keep either sign a. The first nine have total charge 0 in N and +1 in P. In N, holder 9 has upper U. In P it has lower L. The whole ten stays neutral.
2. At the chosen stop on a fresh copy, choose site j from 0 through 8. Route its stock to 8 by successive booked exchanges, with all writes. These detector operations take place outside the release interval. Ask for the unordered UL pair at the end, its exchange sign b, and the charge pattern of the other eight. Resolve the [three commuting signs](../row_13/collective.md#the-five-choices) on positive ranks 12,34,56. The latter questions give five possible rays on the supplied colour space. The instrument must preserve coherence inside each answer.
3. To decide whether to use the answer, reconstruct the possible N layout by assigning U to 9 and L to j. Cycle through its three non-colour positions among 0 to 8 in ascending order. Keep the answer if j immediately follows the unique U, wrapping at the end. Score ab on that ray, zero on every miss. For the other quadrature apply −i on the L companion before the final sign, using the end flux phase of the [transfer clock](sector_clock.md). Never record which order UL had.

This pairs every N layout with exactly one P layout. In P the lone L is at the third position in the cycle, so moving the preceding U back to 9 recovers the unique N partner. Routing a non-colour leaves the six positive ranks in their original order. The two alternatives then agree on everything outside the measured pair by the fixed-exterior tree constraint. The test verifies all 252 pairings times five signs and both quadratures on unrelated amplitudes. An unread boundary-charge record wipes out every signed contrast while preserving the frequencies summed over b.

## A charged quadratic action

Subtracting the two unnormalised first-answer densities gives (Sρ + ρS)/2. Only the N to P cross term contributes to these signs. The component with a positive companion scores zero. Write the N amplitudes in the matched sign basis as rᵢ exp(iφᵢ), with rᵢ > .000039 in replay. Remove the same phases from P and divide its sweep by the N multiplier. Call this relative unitary V = A + iB. Let y₀ be the P component of Sx in these coordinates. Combining both signed contrasts gives exactly

    zᵢ(n) = rᵢ yᵢ(n),     y(n) = Vⁿ y₀.

The first sign supplies the reference through the correlation. No claim is made that either first outcome alone leaves x stationary. This detector resolves 1,260 complex amplitudes relative to N on repeated copies. In particular, a coherence across the two charge sectors that was invisible to every internal cut is now measurable.

For q = Re y, an impulse i j added to y before a sweep has first response K = −B and second T = −(AB + BA). The [unitary elimination](sign_action.md#why-dropping-the-signs-fails) now applies on the **whole** real space with no normalization direction removed. The scalar action per sweep is

    Lₙ = qₙᵀ(B⁻¹A + AB⁻¹)qₙ − 2 qₙᵀB⁻¹ qₙ₊₁ − 2 jₙᵀ qₙ.
    q₃ = T K⁻¹ q₂ − K K⁻ᵀ q₁   after the initial intervention.

The recurrence holds for arbitrary initial complex y. The replay checks inverse residuals below 10⁻⁸ and inverse Frobenius norms below 10,000. This gives a numerical margin against singularity for operator error below .00009. It does not by itself certify individual score weights. The action is local in sweep time, potentially dense across measurement outcomes. Independent drives on every ray are formal sources. The actual experiment uses one binary first measurement.

Withhold the real sign contrast on j = 8, summed over the 28 compatible layouts at count 12. Its target row c is r restricted to those layouts. The two score rows are −cᵀ K K⁻ᵀ and cᵀ T K⁻¹ divided entrywise by r. For the comparison omitting colour signs, take s to be the five-entry norm of r in each layout. Use Dᵢₐ = rᵢ/sₐ on layout a and zero elsewhere. Replace K,T by DᵀKD,DᵀTD, and use s in the scores. This tests a direct conjugate action on those coarser records matching both response matrices with free propagation after launch. It leaves hidden coordinates, source filters and additional memory open.

Choose the route uniformly and score a yes with probability (1 + wᵢ ab/M)/2 on a match, 1/2 otherwise, with M bounding the score row w. Sum 18 M times each yes frequency minus its half baseline. The measured and predicted contrasts agree within 10⁻⁸ on the receipt. At absolute probability error ε = 1.01 × 10⁻¹⁰ including score calibration and rounding, both forecast comparisons cost at most [18(M₁ + M₂) + 4] ε < .000002. These are sufficient simulated precisions.

## Does this fix the onset?

Use the [source-calibrated closest transfer line](sector_clock.md#which-lines-enter) as a **receiver** t. Its selection uses the earlier spectral calculation. Keep the same weights when a control adds exp(iu F₈/3) each sweep. F₈ is 0 on N and 3 on P. This rotates V by exp(iu) and leaves the selected direction unchanged. Form Z = t† y from the two quadratures, choosing one common phase so Z(0) is real positive. For each real component use equal random choices of route and quadrature. The two weights on the real and imaginary signs are the coefficients of that component in (conj tᵢ/rᵢ) zᵢ, including the phase choice. Their magnitudes are below 103. Multiply each centred yes frequency by 36 × 103. The receipt stores probabilities in trillionths, with the line readings ordered by stops 0, 1, 32 sweeps, then by setting, then real and imaginary.

| Companion setting | Signed angle from −arg[Z(32)/Z(0)]/32 | Matched end contrast at count 12 |
|---|---:|---:|
| Original | −.00137583 | −.004560190 + .001139706 i |
| Additional phase .001 | −.00237582 | −.004563589 + .001126020 i |

Use the one-sweep ratio to unwrap the longer delay. The complex error including a 10⁻⁹ receiver eigenvector residual per sweep is at most e = √2 × 36 × 103 ε + 32 × 10⁻⁹, since the transferred vector has norm at most one. The modulus is above .0026. With δ = 2 asin(e/.0026), 33δ < π fixes the branch and δ/32 < .000014 radians per sweep. The unknown bias is the first angle minus the second. Predict the controlled end contrast by rotating the original through three times this measured difference. The error budget is below .0000004. The replay misses by less than 10⁻⁹. No change misses by over .000014.

This tests the transfer phase with no prepared P line. Completeness and the identity of the nearest line still depend on the source calibration. Every internal charge and colour-sign measurement is insensitive to this extra phase. **The transfer frequency can move while the internal response stays fixed.** A folded transfer frequency includes the companion price. It cannot alone identify a lightest free charged excitation or predict a change in its coupling. The [one-loop packet](../../../../../paper/tex_fragments/PARTICLE_TECHNICAL_SUPPLEMENT_PORT.tex) is itself a premise there. This finite action supplies no such running law for [OW-23](https://github.com/openwave-labs/openwave/blob/43a8491195102d0313f08cfff7d0ba50e6bbec13/MODELS.md#L127).

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m "$p.transfer_action"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_transfer_action"
~~~
