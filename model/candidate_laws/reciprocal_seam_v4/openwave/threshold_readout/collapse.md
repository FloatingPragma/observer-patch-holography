# Two wavelengths, one electric price

**The broad wave shifts the lowest line 7.84 times as much as the fine wave. Both shifts stay fixed when the guide doubles in length, even as the first charged gap falls from .252680 to .067037 radians per sweep.** A second comparison using all the lines reads the same electric coefficient, 1/108, on both waves and lengths. It detects a planted 5% change on the longer guide.

[Terminal probabilities](collapse.json) · [Decoder](collapse.py) · [Independent predictions](test_collapse.py) · [Row 23](../row_23/README.md)

## What the holders compare

Use the [same balanced guide and exterior](extent.md#a-common-preparation) on Level 1, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. These are calculated follow-ups on archived wiring. Release the first six or all twelve holders with the single lower initially at holder 4. Use the registered priorities. One sweep spans three aligned local counts including waits.

Add the signed integer pattern u or its negative to the active forward links. Return each added unit along its recorded exterior path, with the opposite sign for subtraction. Each change is a circulation. Frozen exterior prices cancel against the matching parked reference in each individual trial. The two settings have equal power on each guide.

| Wave | Six-holder pattern | Neutral ruler h | k | Shift in radians per sweep |
|---|---|---:|---:|---:|
| Broad | 1,1,0,−1,−1 | .5 | π/3 | .03453061 |
| Fine | 1,−1,0,1,−1 | 1.5 | 2π/3 | .00440247 |

For twelve holders insert a zero between two copies. The [neutral comparison](extent.md#results-with-a-separate-ruler) checks the normalized pattern against the sine wave of each measured h. The same link metric is supplied throughout. Every trial uses integer readings.

Compare release with a parked copy that continues paying the electric price of its initial writing. As in the [coherent arm comparison](arms.md), split equally and recombine with phases 1 and −i on separate copies. Holder 4 reads output probabilities P,Q giving the complex return z(t) = 2P−1 + i(2Q−1). This requires a calibrated coherent switch, aligned phases and no surviving arm record. The parked history exactly matches only the return alternative. All other locations are orthogonal to it. These ideal probabilities require an added apparatus. There is no claim about laboratory shot counts.

Use stops t = 0,…,36. Extend by z(−t) = conjugate z(t). For i,j = 0,…,35 form Tᵢⱼ = z(j−i), Aᵢⱼ = z(j−i+1). In the line expansion z(t) = Σ wₐ exp(−itθₐ), T factors through the weighted Vandermonde matrix and A inserts the diagonal exp(−iθₐ) between the same factors. Restricting to the range of T and whitening therefore recovers all visible phases. Fit the positive weights and predict sweep 43. Every held complex return agrees within 10⁻¹⁰. Erasing coherence fails the rank check in the tested control.

## Which effects cancel exactly?

Write Sᵢⱼ = +1 for location i ≥ cut j, −1 otherwise, with locations numbered from zero. The field is 2Sᵢⱼ + uⱼ. Since Σuⱼ = 0, removing the parked phase leaves the diagonal price d = 4χSu per count. The [registered layer](../../SPEC.md#the-local-comparison) adds g times the outer product of (1,−1) with itself on each active pair. For both lengths g = π/4 and χ = 1/108 from [separate comparisons](origin.md).

**Order.** On a single-marker tree each edge occurs once in a sweep. Expand any principal minor of the sweep product by Cauchy–Binet. A contributing sequence of subsets must return to its initial subset. Changing occupation across an edge changes the count on one side of its cut. No other edge can restore that count. Thus each intermediate subset is identical. The minor factors into the principal minors of the disjoint gates and the inactive phases. After extracting the phase of each occupied location in every layer, the remaining factors depend only on the two endpoints of each visited edge. With fixed layer count and fixed d this product is independent of scheduling. So are the characteristic polynomial and each diagonal resolvent by the cofactor formula, hence every local return. A [cycle control](test_collapse.py) violates the conclusion.

**Visibility and branch.** On this path every pair has nonzero transition magnitude g|sin ω|/ω with ω² = g² + (dᵢ−dⱼ)²/4. An eigenvector zero at the endpoint must vanish there before and after its sole visit. The neighbour must therefore vanish on both sides of that visit too. Through the periodic sweep that neighbour has only one other contact, with only diagonal phases elsewhere. The same argument propagates to the far end. All eigenvectors have endpoint weight, forcing simple lines. Choose θ in (−1,2π−1). At zero probe the angles run from zero to below π by the [free guide dispersion](extent.md). Scaling u mathematically from zero to its integer value moves each angle by at most 3 max|dᵢ| ≤ 4/9, since each layer contributes an integral of a unitary conjugate of the price derivative. The same arc works for the 5% control. No crossing or wrapping changes the lowest line.

**Length.** Reorder the short guide into alternating contacts in two layers and one idle layer. Reflect this schedule into the long guide with only the joining edge in layer three. The price profile mirrors exactly. In the reflection-even subspace the joining exchange vanishes and the sweep reduces to the short sweep. All six short lines are inherited. The uniform zero-probe line is even and remains the lowest by simplicity. This proves the identical shift for both lengths. The tests compare all return probabilities against this reordered calculation.

**Price.** Define the shift as θ₀(0) − [θ₀(u)+θ₀(−u)]/2. It measures how much allowing the lower to respond reduces the sign-averaged phase relative to parking. Summing all lines instead gives the phase of the determinant. Exchange contributes 2g(N−1) for either sign. Subtract the two sums on the continuous branch to obtain

    χ = Σₐ [θₐ(u) − θₐ(−u)] / (24 Σᵢ (Su)ᵢ).

The denominator is nonzero in all four comparisons. The detector recovers .00972222 on a separate altered calculation multiplying the entire electric price by 1.05 on the fine twelve-holder trial. A sign-dependent residual arm phase or another interaction with a nonzero trace could bias this inference. Changes that redistribute phase among lines at constant sum could escape it.

## What this establishes for OW-23

The lowest-line response divided by the internal parked increment 3χ‖u‖² halves upon doubling. The reduction per mobile lower is unchanged. The broad-to-fine ratio also survives this geometry control, yet the independently calibrated constant-price rule predicts every terminal reading. This is a finite polarization response. The measured first gap changes independently of the response, so using that gap alone to locate the onset is unjustified.

[OW-23](../../../../evaluation/EVIDENCE.md#ow-23) requires a change with scale and its physical onset. A constant microscopic price permits a running effective coupling. The [gauge derivation](../../../../../paper/tex_fragments/DEFECT_PARTICLE_CLASSES.tex#L223) distinguishes these normalizations and [RGRepresentationFrontier](../../../../../Lean/Screen/RGRepresentationFrontier.lean) requires matching and thresholds. The missing comparison is a process-selected charged source with an independently identified physical scale predicting where the effective response changes across probes. These two prepared waves supply neither a universal onset nor a rest mass. No law change follows.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m "$m.collapse"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_collapse"
~~~
