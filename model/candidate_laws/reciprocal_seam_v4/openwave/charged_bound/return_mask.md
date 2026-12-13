# Can the same charge pattern return after both ends separate?

**Yes on this sharp v4 release.** Two outside holders can record a split after seven counts and the launch team can recover its original four signed readings at count 28. The joint probability is 42.17 per million attempts. A second experiment tests mixtures of product responses at the two ends. The signed interference exceeds their limit. Removing the electric price reverses this sign while retaining coherent return.

[Calculation](return_mask.py) · [Predicted frequencies](return_mask.json) · [Independent check](test_return_mask.py) · [v3 detector inspiration](https://github.com/Arithmon/observer-patch-holography/blob/a33fbda7a06b59cba3aa18cc2279a9c1c456f2d3/model/candidate_laws/reciprocal_seam/openwave/row_13/collective_charge/temporary_return/README.md)

## The comparison

Use the [enrolled guide](README.md#a-measurement-on-the-guide) on Level 202, radius 13,952, seed 2026120202, release `20261203-electric-seams-v1`. Manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. Guide SHA-256 `03da570cecff0870e8c4b8ed02ee70b4f415cac409acfd4016a63592fd3b1ac3`. The order and contacts come from the archive. The frequencies are simulated follow-ups on a supplied source.

Release charges (+1, −3, +1, +1) in thirds on guide indices (1023, 1024, 1027, 1028), using singles 1, 2, 3 and 5 with equal coherent amplitudes on the six positive name assignments. Elsewhere put vacancies. Start with zero exterior and signed prefix readings. Keep all 2,048 enrolled links and the seven-count priority order, including waits. Appointments use the continuing matched counts of the participating holders since release. The receipt lists their identifiers.

At count seven the first sweep can only reach 1022 through 1029. Holders **1375516542** and **1375516612** at these endpoints can read their own occupancy bits L and R. Both occupied means exactly that the four fail to fit inside any seven consecutive holders. If both are vacant, the four occupy the original six-holder interval. This equivalence depends on the first sweep's reach. Define success at a later appointment by the four original signed readings at their original holders, regardless of positive names. Keep all attempts in the denominator.

Use matched fresh copies in two experiments.

* **Record.** Copy just the two bits at seven, preserving every alternative with the same bits. Write qᵢⱼ for the joint frequency of ij and terminal success. The split rate is .24992176. At count 28 the four q values in order 00, 01, 10, 11 are 649.66, 24.70, 415.83 and 42.17 per million.
* **Phase.** At seven each outside holder applies the same phase z only if occupied, without copying the bit. Read only terminal success. For z = 1, i, −1, −i the predicted frequencies per million are 336.84, 626.20, 1682.04 and 2687.35 at count 28. Setting 1 leaves the release untouched. These are separate experiments. The record arm changes the interference and gives no history to an unobserved run.

All interventions are supplied detector settings. The free release uses the registered gates throughout, with no prescribed outward moves or inverse moves. The v3 idea reused here is comparing phase settings on two readers after a return. No v3 evolution or measured resolution is imported.

## What excludes a mixture of product responses

Write aᵢⱼ for the terminal success amplitudes from the four sectors at count seven, allowing vectors for unresolved alternatives. The phase frequency is

    p(z) = ‖a₀₀ + z(a₀₁ + a₁₀) + z²a₁₁‖².

The qᵢⱼ are the squared norms. For F = ⟨a₀₀,a₁₁⟩ the four readings give

    S = [p(i) + p(−i) − p(1) − p(−1)] / 8 = −Re F.

Under a product response aᵢⱼ = uᵢ ⊗ vⱼ, Cauchy's inequality gives |F| ≤ √(q₀₁ q₁₀). For classical mixtures apply the triangle inequality and Cauchy again over the mixture weights. The bound allows shared classical preparation choices, local losses and unresolved local outputs. It leaves open local operations on shared entangled resources. A violation alone cannot establish communication between the readers or identify an interaction.

The test assumes the same preparations and local responses across settings, with success a conjunction of local readings. Keep setting labels private until after the comparisons. A fixed replay gives S = 0. Setting-dependent preparation or a reader that knows the settings can spoof this experiment.

| Count and operation | S | Independent limit | Absolute F |
|---|---:|---:|---:|
| 14, registered | −20.79 | 136.37 | 136.37 |
| 21, registered | −18.13 | 18.88 | 70.57 |
| 28, registered | **161.83** | **101.34** | 165.51 |
| 28, middle exchange disabled | 73.42 | 111.77 | 111.77 |
| 28, electric price removed | −29.00 | 62.24 | 177.32 |

All entries are per million attempts. Five equally spaced joint phases recover complex F as the second Fourier coefficient. Independent cube-root settings on both holders recover it as the (1,1) coefficient. Both checks are in the receipt.

A nonzero F alone can occur even with the 1025–1026 exchange disabled. In this control each half keeps its total charge. Every right prefix includes the same fixed left contribution, so the signed generator separates into left and right parts. The sharp signed launch and success test are products across that cut. The positive names can be entangled across the cut. For each signed word their amplitudes are uniform over all six permutations. Every move takes that uniform vector to the same uniform vector, and a positive pair exchange fixes it. Both masks and terminal reports ignore the names. This factors out one common vector and leaves product responses in the blocked calculation. The argument would need to be redone for a different name preparation or a name-sensitive apparatus.

Dropping the electric term everywhere preserves a violation using |F|, showing that exchange alone can also correlate the returns. The **signed** comparison at 28 distinguishes these two controls from the registered prediction. The choice of stop and quadrature is exploratory. The [two-stock calibration](cross_phase.md) tests the full complex response against a separate change to the price of an occupied pair.

An absolute uncertainty ε per frequency contributes at most ε/2 to S. Require S − ε/2 > √[(q₀₁ + ε)(q₁₀ + ε)] on the measured values. At ε = .00001 the predicted result clears this test even if every input shifts adversely by ε first. This budget includes calibration and sampling error. No Collider acquisition has established such precision here.

The comparison identifies coherent return and a response shared across the quartet under this preparation. Temporary separation remains compatible with recovering every original signed charge. Permanent binding, the fate of the [moving launch](phase.md), a breakup energy, particle identity and naturally selected preparations remain open.

## Replay

The check expands signed words directly, prices every active link from its two prefixes, and contracts forward and adjoint amplitudes at count 14. The adjoint is a calculation of terminal probabilities. No observer reverses a clock.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.charged_bound
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m "$m.return_mask"
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_return_mask"
~~~
