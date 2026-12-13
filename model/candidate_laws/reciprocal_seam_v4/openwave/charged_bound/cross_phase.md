# Can two occupied seats predict a four-charge return on a different guide?

**Yes, conditional on one exchange rule and the specified preparation.** Calibrate the phase from a Level 1 pair. Then on the Level 202 guide the four launch holders recover their original signed readings at count 14 in **1526.60 per million attempts**. Charging two adjacent positive stocks additively instead predicts **77.48 per million**. The later phase experiment also separates the predictions. Both are calculated tests. The archive supplies the charts and priorities.

[Calculation](cross_phase.py) · [Predictions](cross_phase.json) · [Independent checks](test_cross_phase.py) · [Two-stock sign comparisons](../rest_reference/contact_phase.md) · [Four-charge return](return_mask.md)

## Records at the two scales

On the [Level 1 path](../rest_reference/contact_phase.md#who-compares-what), holders 18 and 28 take the two sign means for each of two preparations A and B at count one. They repeat for two neutral uppers and two charged lowers. Call Z the first mean minus i times the second. On each species set θ = arg(−Z_A Z_B). Take one more reading p, the probability of a sharp neutral transfer after one visit. Use the reciprocal contacts, phase conventions and compensated fields of the pair test.

    g = arcsin √p,     w = θ_upper,     s = θ_upper − θ_lower.

Here g sets hopping, 2g + w is the diagonal exchange price of a pair that exchanges with sign +1, and s prices a flux of three thirds for one count. They have units of radians per matched comparison. Use the short branch 0 < g < π/2. The lower transfer probability |Z_A|² exceeds .49. With no unknown site differences it is at most g²/(g² + s²/4), implying |s| < 1.61 for these inputs. This excludes a hidden multiple of 2π and ensures positive transfer sines. Only w modulo 2π matters on the fixed pair. The charged and neutral angles give g = π/4, s = 1/12, w = −π/2 for v4. The additive comparison gives w = 0 with the same g and s.

On the [Level 202 guide](return_mask.md#the-comparison), start charges (+1, −3, +1, +1) in thirds at indices 1023, 1024, 1027, 1028. Each observer counts continuing records since release, including waits. Retain all trials. With no intervention, ask at count 14 whether all four original signed reports recur. On fresh copies at seven let holders 1375516542 and 1375516612 each apply z to their occupied alternative. Use one bank of matched fresh copies per fifth root of unity. At 28 read the same terminal condition and take the mean of these five frequencies weighted by z⁻². This is the complex coefficient F₂₈ for interference between both outside seats occupied and both vacant at seven. No outsider records occupancy in these phase trials.

| Price rule | Return at 14 | Real F₂₈ | Imaginary F₂₈ | Return error | Complex radius |
|---|---:|---:|---:|---:|---:|
| v4 | 1526.60 | −161.83 | 34.71 | 20.65 | 24.12 |
| Additive pair | 77.48 | 10.82 | 12.16 | 3.48 | 8.48 |

All entries are per million attempts. Errors cover transferring the calibration under the assumptions below. The predictions stay separated with another ten per million absolute error on each terminal frequency. This is a required resolution. It has yet to be established on an instrument.

## Why the phase transfers

The Level 1 tests have identical labels. In the quartet the three positive names are **distinct**. Prepare equal coherent amplitudes on all six permutations. A positive pair exchange permutes those names and fixes their uniform vector. The charged positions and all masks ignore names. Consequently every step preserves this vector, even when positive and lower stocks change places. On this subspace a positive pair has the same exchange sign as an identical pair. An alternating name amplitude gives the opposite sign and invalidates that transfer.

Use the [registered generator](../../SPEC.md#the-local-comparison) for every vacancy hop and mixed pair. Keep the entire seven-count schedule and zero exterior. On every link, including inactive ones, charge the signed prefix E at s E²/9. On an active positive pair apply exp(−i(2g+w)) in addition to the electric phase. At the registered setting that extra factor is one. The additive control changes just this pair factor in the quartet and the corresponding identical pair factor in the calibration. Both retain mixed exchange and electric feedback. This tests a particular alternative.

The inference assumes common coefficients across charts, species and contacts, the square of the signed prefix, the calibrated sign apparatus and no unknown site differences during flight. The two-stock readings alone cannot enforce those choices. The return appointments were already studied in the [mask test](return_mask.md). They enter no parameter fit. This is a consistency check across preparations.

## Sensitivity and error budget

At the registered setting, hold g and s fixed and vary w. The slopes per radian in millionths are −2519.07 for the return at 14 and (2.81, −440.18) for the two components of F₂₈. A large finite change can reverse the sign of the real component despite its small local slope. To test a small phase change use the unmarked return and the complex coefficient together. A sign alone is a poor estimator here.

Let each input mean and transfer probability have absolute error ε = 10⁻⁵ including setting error. Around the listed readings the derivative of arcsin √p is below 1.01. Each |Z| exceeds .706, so each two-factor angle error is at most 2 arcsin(√2 ε/.706). In order (g,s,w) take component bounds D = ε (1.01, 8.04, 4.02). This test needs tighter inputs than the example in the two-stock test.

The actual contact order confines every occupied site through count 28 to indices 1018–1034. On this interval one matching has generator derivative norms at most (8,15,1). Each of at most four occupied contacts contributes at most two for g, including the fixed positive pair. The sum of squared prefixes divided by nine is at most 131/9. At most one positive pair is active. For a scalar amplitude through n counts write K = n(8,15,1). Differentiating each unitary by insertion of its generator derivative and integrating the ordered insertions bounds the kth directional derivative by (K · |direction|)ᵏ. The projections identifying either flag sector are contractions. For the unmarked return use the original unsplit unitary.

For each amplitude use central differences d with step h = 10⁻⁶. Taylor's bound on its change over the full calibration box is

    r = Σᵢ Dᵢ (|dᵢ| + h² Kᵢ³/6) + (D · K)²/2 + 10⁻⁸.

Round each slope bound |dᵢ| + h² Kᵢ³/6 up to a multiple of 10⁻⁷ before forming r. The signed derivatives with respect to w above use the derivative of the pair factor at every active step. The last allowance assumes absolute numerical errors below 10⁻¹¹ per evaluated amplitude, including the difference samples. The independent calculation uses direct signed words, scalar two-seat evolutions and contraction from both ends of the time interval. Agreement is checked to 2 × 10⁻¹³. This is a numerical check, without interval arithmetic. For return amplitude a use error 2|a|r + r². For F₂₈ = conjugate(b) c use |b|r_c + |c|r_b + r_b r_c. Fourier weights have absolute sum one.

All paths keep the same stock totals at each count. An additive rest price per stock multiplies every amplitude by the same phase, cancelling from both readings. Neither a negative w nor a negative real interference establishes attraction, a conserved binding energy or a rest mass.

## Sources and replay

Release `20261203-electric-seams-v1`. Level 1 seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Level 202 radius 13,952, seed 2026120202, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. Guide SHA-256 `03da570cecff0870e8c4b8ed02ee70b4f415cac409acfd4016a63592fd3b1ac3`.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave
.venv/bin/python -B -W error -m "$p.rest_reference.contact_phase"
.venv/bin/python -B -W error -m "$p.charged_bound.cross_phase"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.charged_bound.test_cross_phase"
~~~
