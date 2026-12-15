# How far would the measured energy have to spread?

**A positive distribution along the guide still fails the seven regional sign comparisons.** At one radius, allowing energy elsewhere can reproduce every modal sign-word slope, but more than 29% of the highest mode's energy must lie off the entire guide. For the full regional density entropy at the half-quiet reference, even arbitrarily spread positive energy fails. A single three-holder population bound decides that case.

[Regional detector and controls](guide_entropy.md) · [Sweep frequencies and beats](edge_action.md) · [Computed readings](guide_support.json) · [Calculation](guide_support.py) · [Independent bounds](test_guide_support.py)

## 2a · Match the records and change one launch weight

Use A…G of [the seven-holder registration](seven_flow.md#2a--identify-the-holders-before-predicting-anything). Release `20261203-electric-seams-v1`, `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. Keep one colour 2, six colours 1, equal charges, the same exterior and the same matched continuing writes. The archive supplies the guide. The preparations and terminal questions are simulated follow-ups.

Label the seven distinct modes in increasing order of relative frequency ω₀…ω₆ on the continuous release branch, in radians per four writes. Mode zero is the quiet direction. Test steady mixtures, meaning preparations invariant after a complete sweep. Distinct phases make them mixtures of these modes. Mode weights are inferred independently by the [six local readings](guide_balance.md) at eight. Use the [same stationary reference](guide_entropy.md) with quiet fraction r in (0,1) added to a uniform mixture of the seven modes. Exchange an infinitesimal amount of probability from mode zero to mode k. Each such change admits both signs. These six interventions span the steady variations.

On matched copies at write five, record all local ± signs and retain every joint outcome. Compare seven marginals AB, ABCF, BCD, CDEG, DE, BF, DG. Repeat at six, seven or eight on separate copies. Do not keep the preparation label in the entropy register. For a group of m holders let n be its sighting probability in mode k and F the squared sum of that mode's amplitudes in the group. The latter is accessible from the signs since the mean squared sum of the m signs is m+2(F−n). Equivalently each pair product has mean twice the corresponding real coherence.

For this sign register the entropy slopes are

    Sᵢₖ = hₘ [m(m−1)/7 + n − F],

with [the measured-word factors hₘ](guide_entropy.md#2a--one-set-of-overlapping-records). This identity follows by differentiating the whole word distribution. When the holder populations vary, the change in the sum of odd prices alone would omit the change of the diagonal contribution.

## A different register gives a sharp local test

Suppose instead one uses the full entropy of the regional density operator. At C take BCD, include the all-1 outcome when the mark is outside, and use r=1/2. The regional eigenvalues at the reference are 4/7 for that outcome, 2/7 for the uniform direction inside, and 1/14 twice. The derivative toward mode three relative to quiet is therefore

    ln(8)(n−3/7) + ln(4)(3/7−F/3)  ≤  ln(8)(n−1/7).

The [interval test](test_guide_support.py) gives n<.097 at all four stops, while ω₃=.919572… is positive. Thus this slope is **below −.095 nats**. Direct diagonalization gives slopes about −.09582 at five and eight, −.17869 at six and seven. Only n<1/7 is needed for the sign. Absolute error below .045 in the measured group probability would suffice at this calibration. The calculation concerns this choice of full regional entropy on the one-marker support. A measurement in the reference eigenbasis also gives its first derivative. It is distinct from the local sign-word experiment.

## 2b · What is being tested about energy?

Adopt the [conditional flat survey](guide_entropy.md#2b--a-conditional-test-of-the-common-stress-premise-g2) with equal open radii 1<R≤2b, where b²=(1+1/√5)/2. These are proposed rest regions in the calibrated chart. The local measurements do not prove that they are proper balls.

Test a fixed nonnegative energy profile for each mode with integral ωₖ up to a common positive conversion. Require that mixtures average the same profiles. The quiet mode then has zero energy everywhere. Write μₖ for the probability distribution of energy in each nonzero mode, with point masses allowed, and zᵢ for the seven centres. The proposed leading [G2](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293) relation is

    Sᵢₖ / ωₖ = c R ∫ Wᵢ(z) dμₖ(z),     Wᵢ(z) = (1−|z−zᵢ|²/R²)₊.

The gain c>0 absorbs π and the conversion. The negative full-entropy slope above violates this relation at C for **every** spatial support. The argument requires positive *relative* profiles with the stated zero. A changing subtraction of a nonzero background, signed local stress or an extra regional term would need its own test.

### The seven sign words force energy off the guide

For the original sign register define Uₖ = Σᵢ Sᵢₖ/ωₖ. At r=1/2 and count five the readings give U₁=1.46401… and U₆=.289118…. At every r in (0,1), **U₁>4.8 U₆>0** at all four stops, hence also for any common average conditional on the recorded stop.

To check the uniform bound, the [test](test_guide_support.py) isolates the six simple roots of the [sweep pencil](test_edge_action.py). For each zₖ=exp(−iωₖ) it forms the spectral projector as the product over j≠k of (sweep−zⱼI)/(zₖ−zⱼ), then propagates through the intervening contacts. Interval arithmetic gives m(m−1)/7+n−F>.009 for every nonzero mode and region. The coefficients of h₂,h₃,h₄ in U₁ are greater than .32, 4.38, 6.98 respectively. In U₆ they are below .54, .405, 1.34. The [reference bounds](guide_entropy.md) give h₄≥.9h₃. Also h₂/h₃ increases because the ratio of their derivatives increases. Its upper endpoint is below 5/4 since 9⁸<13⁵·5³. Substitution in U₁−4.8 U₆ leaves more than .089h₃.

Let W be the sum of the seven normalized kernels. It is below 3.386 **everywhere**. For any subset J of contributing balls, the sum of the unclipped weights on J is maximal at the centroid of their centres. That upper bound is

    |J| − Σᵢ<ⱼ in J |zᵢ−zⱼ|² / (|J| R²).

The test checks all 127 nonempty subsets with exact distances at the largest radius. In contrast W≥1 along every straight unit segment of the guide. At distance x along it, its two endpoints alone contribute at least 2−[x²+(1−x)²]/R². Therefore

    ∫ W dμ₆ < 3.386 / 4.8 < .71.

This places more than 29% of that mode's energy off even the union of the six segments. Within distance 1/4 of the guide, W≥7/8. For a nearest point interior to a segment, add twice the squared perpendicular distance to the bracket above. For a nearest endpoint, its own kernel already suffices. Thus **more than 19% must lie outside that whole tube**. These are requirements of the proposed interpretation, not observations of an energy cloud.

### Why unconstrained placement can pass one radius

Fix one reference, one stop or recorded average, and one radius. Move each centre outward along the chart normal by √(R²−1), with opposite signs on the two layers. At its displaced point the centre's kernel is 1/R² and every other kernel is zero, since all initial separations are at least one. Give μₖ mass R Sᵢₖ/(c ωₖ) at each such point. The common choice c=R maxₖ Uₖ makes all masses sum to at most one. Put any remainder beyond all the balls. The same profiles now reproduce all six derivatives, hence all steady first variations there. The [control](guide_support.py) uses gain cR and checks this fit. Both the support and gain were chosen from the answers. They supply no calibration of gravity.

**A held radius would decide more.** If a second proper radius R₂>R₁ were available in this interval, with the same reference, holders, outcomes, profiles and conversion, the measured sign-word slopes would be identical. The positive integral instead predicts Sᵢₖ(R₂)≥(R₂/R₁) Sᵢₖ(R₁), because each Wᵢ is nondecreasing in R. A positive reading cannot satisfy both. This requires two actual radius calibrations and an unchanged register. Additional spatial records or corrections to the leading kernel would change the premise.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.guide_support"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_guide_support"
~~~
