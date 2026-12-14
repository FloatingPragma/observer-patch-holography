# Can one field energy predict the entropy response of two faces?

**Two releases give the same transverse energy and different entropy slopes.** Both start with the same field readings and use one exchange. The entropy slopes on faces 40 and 41 differ by .006137 nats per unit admixture into the c5 vacuum. A control that also matches the final charge frequencies gives a smaller difference of .001413. It compares a moving pair with a parked pair.

[Calibration and results](pair_region.json) · [Calculation](pair_region.py) · [Independent checks](pair_region_test.py) · [Full energy reader](SPHERE.md)

## What the holders compare

Use the Level 3 chart of release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`. This is a prepared simulation of the [separate joint proposal](ACTION.md) on the [registered chart](sphere_input.py). The archive supplies the contact and calibration inputs. The simulated field outcomes are separate from settlement.

Holders 84 and 87 each count one contact from release on seam 123. Use terminal copies at that count. Prepare the two words of [the sphere experiment](SPHERE.md), including the +3 write of the second word. In the phase trials use (sharp + exp(iφ) other)/√2. Each word occurs with probability one half. Their different material labels remove interference in the initial field marginal. Keep the relative phase available to the joint exchange.

* Read the lower frequency at 87 and the transverse H_eff above vacuum on separate copies, in the unit-action convention of the sphere experiment. Its local reconstruction uses neighbouring readings. Every phase trial and the parked mixture start at .040210948.
* On other copies ask the field readers of 40 and 41 for Q² or for (P−rZ)² together with Z. Take Q = (q₄₀−q₄₁)/√2, P = (P̄₄₀−P̄₄₁)/√2 and Z = (P̄₄₀+P̄₄₁)/√2. The calibrated flux P̄ subtracts one sixth of the local circulation from raw flux. Q uses the transverse link reading. Inferring it from the total electric reading requires subtracting the calibrated gradient contribution for the measured stock word. Keep raw second moments, including displacement. Use all attempts.
* The chosen algebra retains the relative potential and both centred fluxes. It omits the stock, controller, other faces and longitudinal field. Here [Q,P] = i and Z commutes with both. Removing the uniform potential leaves the commutator unchanged because Q is a difference.

## A faithful local reference

Use the c5 vacuum of the free field on this chart. On the nonuniform modes its variances are 1/(2ν) and ν/2 with zero symmetric cross moment. Project as in [the complete field measurement](SPHERE.md#recover-the-complete-face-records). The result on the pair has

    r = cov(P,Z)/var(Z) = .001606550
    x = var(Q) = .217378763       y = var(P−rZ) = 1.172352025
    var(Z) = .987785648           m = √(xy) = .504821189.

The reference is Gaussian. Given Z, shifting P by rZ makes the remaining oscillator independent of Z. Squeezing the oscillator to equal variances m gives a thermal oscillator of mean occupation m−½ > 0. Thus its negative log density, up to a constant, is

    K = m atanh(1/(2m)) [Q²/x + (P−rZ)²/y]
      = 6.200042485 Q² + 1.149618489 (P−rZ)².

The central distribution is unchanged **at this one count**. To see why, write L = CᵀC and e = Cᵀ e₁₂₃, so e has +1 and −1 on 40 and 41. The interaction adds a momentum impulse along e before the free step. Its contribution to terminal centred flux is along (I−h² L A⁻¹/2)e. The explicit electric write at the end contributes along e. Both vectors sum to zero on this pair since the areas are one and (Le)₄₀, (Le)₄₁ are 7, −7. The free step preserves the vacuum. This argument fixes the **marginal** of Z, allowing the conditional output to depend on it. On neighbouring faces 39 and 40 the mixed launch changes the central second moment by .015116. Their centre cannot be dropped by this argument.

## Why the reading is an entropy derivative

Mix the output into the local reference with probability t, without revealing the choice to the receiver. Use the conditional von Neumann entropy averaged over Z. At the fixed centre this also gives the full entropy change with any fixed convention for the classical register. For local reference R, output W and Rₜ = (1−t)R + tW, the right derivative at zero is **⟨K⟩_W − ⟨K⟩_R**.

Indeed, use relative entropy D on the conditional oscillators averaged over Z. D(W‖R) is finite because K has finite mean and the oscillator entropy is bounded by that of a thermal oscillator at that mean occupation. The entropy change equals t times the stated slope minus D(Rₜ‖R). Expanding the logarithms gives

    0 ≤ D(Rₜ‖R)/t ≤ D(W‖R) − D(W‖Rₜ).

Lower semicontinuity makes the right side tend to zero. This requires no Gaussian assumption on W. The experiment determines a derivative at the reference. The entropy of a finite release and its relative entropy need additional readings.

## Matching energy while varying the phase

Measure each row on the mixed launch and take half differences between opposite phases, first 0 and π, then π/2 and −π/2. The two-word probabilities are linear in the input density, so each reading at phase φ equals its mixed value plus its row dotted into (cos φ,sin φ).

| Reading | Mixed | Cosine | Sine |
|---|---:|---:|---:|
| Transverse energy E | .042622484 | −.019603641 | .034409008 |
| Entropy slope Dₛ | .093660718 | −.046381236 | .075211030 |
| Lower frequency p | .500000000 | −.015845720 | .497309945 |

Choose a unit vector perpendicular to the E row and its opposite. Only the energy row sets these phases. They give E = .042622484 with slopes **.090592094 and .096729343**. The lower frequencies differ, .732411 and .267589.

For the second comparison choose the unit vector perpendicular to the p row with positive cosine. Mix this active launch with the active fair mixture. Choose the fraction (.130368242) by matching the parked energy. Both give .040210948 and p = ½. The active slope is **.087929406** against **.086516410** parked. Here the controller setting differs. Neither comparison holds the exchange sign or interaction work fixed.

## Resolution and reproduction

The calculation integrates the exact two-word exponential in the single sampled Gaussian coordinate z using 24 Hermite nodes. Its derivative supplies the conjugate quadrature by acting with −2i ∂/∂z on the evolved Gaussian amplitude. The [tests](pair_region_test.py) compare 12 nodes, the four-direction Fock calculation on the six sphere arms and a separate one-mode propagation at the selected phases. Agreement is numerical.

With exact chart, phase and reference calibrations, allow 10⁻⁵ absolute error per terminal second moment and tip frequency, including numerical error. The [local energy difference](SPHERE.md) then has error below 3.14 × 10⁻⁵ at a common initial energy. A slope has error below 7.36 × 10⁻⁵. Allowing the response rows to vary in these bounds, the test gives **more than .0056** for twice the absolute determinant of the E and Dₛ rows divided by the E row norm. This is the slope contrast at the exact energy match for each admissible calibration. The second match gives **more than .001**. Finite precision in setting a chosen phase introduces a separate mismatch.

This rules out a universal conversion from complete transverse energy alone to the first entropy variation of this two-face reader on these preparations. It supplies a calibrated local quadratic reading. A [regional stress comparison](../rest_reference/stress.md) would also need a physically identified region and kernel, source and controller accounting, and the appropriate fixed-volume area response. The selected faces and their assigned areas establish none of those geometric premises.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.joint_field
.venv/bin/python -B -W error -m "$p.pair_region"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.pair_region_test"
~~~
